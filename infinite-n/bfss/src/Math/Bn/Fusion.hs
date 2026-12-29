{-# OPTIONS_GHC -Wno-orphans #-}
{-# LANGUAGE DataKinds               #-}
{-# LANGUAGE DefaultSignatures       #-}
{-# LANGUAGE DeriveAnyClass          #-}
{-# LANGUAGE DerivingStrategies      #-}
{-# LANGUAGE LambdaCase              #-}
{-# LANGUAGE NoFieldSelectors        #-}
{-# LANGUAGE OverloadedRecordDot     #-}
{-# LANGUAGE PatternSynonyms         #-}
{-# LANGUAGE TemplateHaskell         #-}
{-# LANGUAGE TupleSections           #-}
{-# LANGUAGE TypeFamilies            #-}
{-# LANGUAGE UndecidableInstances    #-}
{-# LANGUAGE UndecidableSuperClasses #-}

-- | Fusing two intertwiners of Bn into one, and exchanging them. An
-- intertwiner takes the irrep of one highest weight to the tensor product of
-- another irrep with the vector or the spinor. Two in a row are one
-- intertwiner for the tensor product: the fusion matrix says which, and the
-- exchange matrix follows from it. Both are matrices of rational functions
-- of the highest weight. They take long to compute, so they are kept in files
-- that are compiled into the program ('writeFusionData').
module Math.Bn.Fusion
  ( writeFusionData
  , fusionDataForWeight
  , fusionMatrix
  , unFusionMatrix
  , swapTensor
  , HasFusion (..)
  ) where

import Bootstrap.Math.FreeVect    (FreeVect, (*^))
import Bootstrap.Math.FreeVect    qualified as FreeVect
import Bootstrap.Math.VectorSpace qualified as VS
import Control.Monad              (unless)
import Data.ByteString            qualified as ByteString
import Data.List.Extra            qualified as List
import Data.Map.Strict            (Map)
import Data.Map.Strict            qualified as Map
import Data.Matrix                (Matrix)
import Data.Matrix                qualified as Matrix
import Data.MemoTrie              (HasTrie (..), memo)
import Data.Proxy                 (Proxy (..))
import Data.Store                 (Store, encode)
import Data.Store.Instances       ()
import GHC.Generics               (Generic)
import Math.Bn.FusionPathTH       (mkHasFusionPathInstance)
import Math.Bn.Representation     (HasBasis, Representation, Vector,
                                   conjugateGenerator, dotGenerator,
                                   positiveRootVectors, rho, tensorAction,
                                   type (⊗) ((:⊗)), weightSpaceMap)
import Math.Bn.Spinor             (Spinor)
import Math.Bn.Weight             (HasWeight (..), Weight, dotWeight,
                                   isPositiveWeight, toNaturalBasis)
import Math.FreeVectUtil          (dotToFreeVect, kroneckerDelta)
import Math.MultiRational         (AffineForm (..), MultiRational,
                                   constMultiRational, inverseAffineForm)
import System.Directory           (doesFileExist)

-------- The fusion matrix --------

-- The fusion matrix J(lambda) is the solution of the form 1 + (terms that
-- lower the first factor and raise the second) of
--
-- > [J, 1 ⊗ theta] = (sum over positive roots a of e_{-a} ⊗ e_a) J,
--
-- with theta as in 'thetaEVal' and e_{-a}, e_a dual to each other. This is
-- the equation of Arnaudon, Buffenoir, Ragoucy and Roche (q-alg/9712037), for
-- the Lie algebra itself rather than its q-deformation. In a basis of weight
-- vectors the commutator is a number times each entry of J, so iterating the
-- equation gives J after as many steps as there are weights to pass.

inFusionLowerTriangularImage :: (HasWeight r1 n, HasWeight r2 n) => (r1 ⊗ r2) n -> (r1 ⊗ r2) n -> Bool
inFusionLowerTriangularImage (u1 :⊗ u2) (v1 :⊗ v2) =
  isPositiveWeight (weight u1 - weight v1) &&
  isPositiveWeight (weight v2 - weight u2)

opToMatrix :: (Ord b, Num k) => (b -> FreeVect b k) -> [b] -> Matrix k
opToMatrix f xs = Matrix.transpose $ Matrix.fromLists $ map (coeffs . f) xs
  where
    coeffs y = map (flip FreeVect.coeff y) xs

-- | We define theta = (lambda+rho).h - 1/2 \sum_i h_i^2. This is
-- diagonalized on weight-vectors, and this function computes its
-- eigenvalue, as an AffineForm of lambda.
thetaEVal :: (Representation v n, HasWeight v n) => v n -> AffineForm n Rational
thetaEVal v = MkAffineForm (toNaturalBasis mu) (hRho - hSq/2)
  where
    mu = weight v
    hSq  = dotWeight mu  mu
    hRho = dotWeight rho mu

oneTensorThetaEVal :: (Representation v2 n, HasWeight v2 n) => (v1 ⊗ v2) n -> AffineForm n Rational
oneTensorThetaEVal (_ :⊗ v) = thetaEVal v

fusionUnFusionMatrix
  :: forall r1 r2 n . (Representation r1 n, Representation r2 n, HasWeight r1 n, HasWeight r2 n, HasBasis (r1 n), HasBasis (r2 n))
  => Proxy (r1 ⊗ r2)
  -> Weight n
  -> (Matrix (MultiRational n), Matrix (MultiRational n))
fusionUnFusionMatrix _ mu = (go (len-1), goInverse (len-1))
  where
    tensorBasis = weightSpaceMap @(r1 ⊗ r2) @n Map.! mu
    len = length tensorBasis
    ident = Matrix.identity len
    go 0 = ident
    go k = ident - Matrix.elementwiseUnsafe (*) oneInvTensorThetaFactors (positiveRootSumMat * go (k-1))

    goInverse 0 = ident
    goInverse k = ident + Matrix.elementwiseUnsafe (*) oneInvTensorThetaFactors (goInverse (k-1) * positiveRootSumMat)

    oneInvTensorThetaFactors = Matrix.fromLists $ do
      t1 <- tensorBasis
      pure $ do
        t2 <- tensorBasis
        pure $
          if inFusionLowerTriangularImage t2 t1
          then inverseAffineForm (oneTensorThetaEVal t1 VS.^-^ oneTensorThetaEVal t2)
          else 0

    positiveRootSumMat =
      constMultiRational <$> opToMatrix posRootSum tensorBasis
    posRootSum tensor = sum $ do
      ea <- positiveRootVectors
      pure $
        (1/dotGenerator (conjugateGenerator ea) ea) *^
        tensorAction (conjugateGenerator ea :⊗ ea) tensor

data FusionData r1 r2 n = MkFusionData
  { j12           :: Matrix (MultiRational n)
  , j12Inv        :: Matrix (MultiRational n)
  , r12           :: Matrix (MultiRational n)
  , tensorBasis12 :: [(r1 ⊗ r2) n]
  , tensorBasis21 :: [(r2 ⊗ r1) n]
  } deriving (Eq, Ord, Show, Generic, Store)

swapTensor :: (r1 ⊗ r2) n -> (r2 ⊗ r1) n
swapTensor (v1 :⊗ v2) = v2 :⊗ v1

fusionData
  :: forall r1 r2 n . (Representation r1 n, Representation r2 n, HasWeight r1 n, HasWeight r2 n, HasBasis (r1 n), HasBasis (r2 n))
  => Proxy (r1 ⊗ r2)
  -> Weight n
  -> FusionData r1 r2 n
fusionData p lambda = MkFusionData
  { j12 = j12
  , j12Inv = j12Inv
  , r12 = r12
  , tensorBasis12 = tensorBasis12
  , tensorBasis21 = tensorBasis21
  }
  where
    (j12, j12Inv) = fusionUnFusionMatrix p lambda
    (_,   j21Inv) = fusionUnFusionMatrix (Proxy @(r2 ⊗ r1)) lambda
    tensorBasis12 = weightSpaceMap Map.! lambda
    tensorBasis21 = weightSpaceMap Map.! lambda
    swap12 = Matrix.transpose $ Matrix.fromLists $ do
      t <- map swapTensor tensorBasis12
      pure $ map (kroneckerDelta t) tensorBasis21
    r12 = j21Inv * swap12 * j12

type FusionDataMap r1 r2 n = Map (Weight n) (FusionData r1 r2 n)

fusionDataMapImpl
  :: forall r1 r2 n .
     ( Representation r1 n
     , Representation r2 n
     , HasWeight r1 n
     , HasWeight r2 n
     , HasBasis (r1 n)
     , HasBasis (r2 n)
     )
  => FusionDataMap r1 r2 n
fusionDataMapImpl =
  Map.fromList
    [ ( mu
      , fusionData (Proxy @(r1 ⊗ r2)) mu
      )
    | mu <- Map.keys (weightSpaceMap @(r1 ⊗ r2) @n)
    ]

-- | Does not overwrite an existing file.
writeFusionDataMap
  :: forall r1 r2 n . HasFusionPath r1 r2 n
  => Proxy ((r1 ⊗ r2) n)
  -> IO ()
writeFusionDataMap p = do
  let path = fusionDataPath p
  exists <- doesFileExist path
  unless exists $ do
    putStrLn $ "Writing fusion data: " <> path
    ByteString.writeFile path (encode (fusionDataMapImpl @r1 @r2 @n))

class (Representation r1 n, Representation r2 n, HasWeight r1 n, HasWeight r2 n, HasBasis (r1 n), HasBasis (r2 n), Store (r1 n), Store (r2 n)) => HasFusionPath r1 r2 n where
  fusionDataPath :: Proxy ((r1 ⊗ r2) n) -> FilePath
  maybeFusionDataMap :: Maybe (FusionDataMap r1 r2 n)

fusionDataMap :: HasFusionPath r1 r2 n => FusionDataMap r1 r2 n
fusionDataMap = case maybeFusionDataMap of
  Just fusionMap -> fusionMap
  Nothing -> error "Fusion map not found. Try running writeFusionData to generate it."

fusionDataForWeight :: forall r1 r2 n . HasFusionPath r1 r2 n => Weight n -> FusionData r1 r2 n
fusionDataForWeight lambda = fusionDataMap Map.! lambda

fusionMatrix :: forall r1 r2 n . HasFusionPath r1 r2 n => Proxy (r1 ⊗ r2) -> Weight n -> Matrix (MultiRational n)
fusionMatrix _ lambda = (fusionDataForWeight @r1 @r2 lambda).j12

unFusionMatrix :: forall r1 r2 n . HasFusionPath r1 r2 n => Proxy (r1 ⊗ r2) -> Weight n -> Matrix (MultiRational n)
unFusionMatrix _ lambda = (fusionDataForWeight @r1 @r2 lambda).j12Inv

$(mkHasFusionPathInstance ''HasFusionPath ''Vector ''Vector 1)
$(mkHasFusionPathInstance ''HasFusionPath ''Vector ''Spinor 1)
$(mkHasFusionPathInstance ''HasFusionPath ''Spinor ''Vector 1)
$(mkHasFusionPathInstance ''HasFusionPath ''Spinor ''Spinor 1)
$(mkHasFusionPathInstance ''HasFusionPath ''Vector ''Vector 2)
$(mkHasFusionPathInstance ''HasFusionPath ''Vector ''Spinor 2)
$(mkHasFusionPathInstance ''HasFusionPath ''Spinor ''Vector 2)
$(mkHasFusionPathInstance ''HasFusionPath ''Spinor ''Spinor 2)
$(mkHasFusionPathInstance ''HasFusionPath ''Vector ''Vector 3)
$(mkHasFusionPathInstance ''HasFusionPath ''Vector ''Spinor 3)
$(mkHasFusionPathInstance ''HasFusionPath ''Spinor ''Vector 3)
$(mkHasFusionPathInstance ''HasFusionPath ''Spinor ''Spinor 3)
$(mkHasFusionPathInstance ''HasFusionPath ''Vector ''Vector 4)
$(mkHasFusionPathInstance ''HasFusionPath ''Vector ''Spinor 4)
$(mkHasFusionPathInstance ''HasFusionPath ''Spinor ''Vector 4)
$(mkHasFusionPathInstance ''HasFusionPath ''Spinor ''Spinor 4)

writeFusionData :: IO ()
writeFusionData = do
  writeFusionDataMap (Proxy @((Vector ⊗ Vector) 1))
  writeFusionDataMap (Proxy @((Vector ⊗ Spinor) 1))
  writeFusionDataMap (Proxy @((Spinor ⊗ Vector) 1))
  writeFusionDataMap (Proxy @((Spinor ⊗ Spinor) 1))
  writeFusionDataMap (Proxy @((Vector ⊗ Vector) 2))
  writeFusionDataMap (Proxy @((Vector ⊗ Spinor) 2))
  writeFusionDataMap (Proxy @((Spinor ⊗ Vector) 2))
  writeFusionDataMap (Proxy @((Spinor ⊗ Spinor) 2))
  writeFusionDataMap (Proxy @((Vector ⊗ Vector) 3))
  writeFusionDataMap (Proxy @((Vector ⊗ Spinor) 3))
  writeFusionDataMap (Proxy @((Spinor ⊗ Vector) 3))
  writeFusionDataMap (Proxy @((Spinor ⊗ Spinor) 3))
  writeFusionDataMap (Proxy @((Vector ⊗ Vector) 4))
  writeFusionDataMap (Proxy @((Vector ⊗ Spinor) 4))
  writeFusionDataMap (Proxy @((Spinor ⊗ Vector) 4))
  writeFusionDataMap (Proxy @((Spinor ⊗ Spinor) 4))

-- | This class is primarily a type-indexed memoization boundary. Every instance
-- dictionary carries memo tables for the methods below.
class (HasFusionPath r1 r2 n, HasTrie (r1 n), HasTrie (r2 n), Show (r1 n), (Show (r2 n))) => HasFusion r1 r2 n where
  fuseIntertwinersSymbolic :: (r1 n, r2 n) -> FreeVect ((r1 ⊗ r2) n) (MultiRational n)
  {-# NOINLINE fuseIntertwinersSymbolic #-}
  fuseIntertwinersSymbolic = memo fuseIntertwinersImpl

  unfuseIntertwinersSymbolic :: (r1 ⊗ r2) n -> FreeVect (r1 n, r2 n) (MultiRational n)
  {-# NOINLINE unfuseIntertwinersSymbolic #-}
  unfuseIntertwinersSymbolic = memo unfuseIntertwinersImpl

  swapIntertwinersSymbolic :: (r1 n, r2 n) -> FreeVect (r2 n, r1 n) (MultiRational n)
  {-# NOINLINE swapIntertwinersSymbolic #-}
  swapIntertwinersSymbolic = memo swapIntertwinersImpl

-- | We use the convention that un-fused intertwiner pairs are represented by
-- tuples, while fused intertwiners are represented by tensors.
fuseIntertwinersImpl
  :: forall r1 r2 n . HasFusion r1 r2 n
  => (r1 n, r2 n)
  -> FreeVect ((r1 ⊗ r2) n) (MultiRational n)
fuseIntertwinersImpl (v1, v2) =
  dotToFreeVect tensorBasis j12Col
  where
    t = v1 :⊗ v2
    lambda = weight t
    j12 = fusionMatrix (Proxy @(r1 ⊗ r2)) lambda
    tensorBasis = (fusionDataForWeight lambda).tensorBasis12
    index = case List.findIndex (== t) tensorBasis of
      Just i  -> i
      Nothing -> error "Couldn't find vector in weight space"
    j12Col = Matrix.getCol (index + 1) j12

tensorToPair :: (r1 ⊗ r2) n -> (r1 n, r2 n)
tensorToPair (v1 :⊗ v2) = (v1,v2)

unfuseIntertwinersImpl
  :: forall r1 r2 n . HasFusion r1 r2 n
  => (r1 ⊗ r2) n
  -> FreeVect (r1 n, r2 n) (MultiRational n)
unfuseIntertwinersImpl t =
  dotToFreeVect (map tensorToPair tensorBasis) j12InvCol
  where
    lambda = weight t
    j12Inv = unFusionMatrix (Proxy @(r1 ⊗ r2)) lambda
    tensorBasis = (fusionDataForWeight lambda).tensorBasis12
    index = case List.findIndex (== t) tensorBasis of
      Just i  -> i
      Nothing -> error "Couldn't find vector in weight space"
    j12InvCol = Matrix.getCol (index + 1) j12Inv

swapIntertwinersImpl
  :: HasFusion r1 r2 n
  => (r1 n, r2 n)
  -> FreeVect (r2 n, r1 n) (MultiRational n)
swapIntertwinersImpl (v1, v2) =
  dotToFreeVect (map tensorToPair tensorBasis21) r12Col
  where
    t = v1 :⊗ v2
    lambda = weight t
    fuseData = fusionDataForWeight lambda
    tensorBasis12 = fuseData.tensorBasis12
    tensorBasis21 = fuseData.tensorBasis21
    r12 = fuseData.r12
    index = case List.findIndex (== t) tensorBasis12 of
      Just i  -> i
      Nothing -> error "Couldn't find vector in tensorBasis12"
    r12Col = Matrix.getCol (index + 1) r12

-- Instances for vectors and spinors for n=1,2,3,4.

instance HasFusion Spinor Spinor 1
instance HasFusion Spinor Vector 1
instance HasFusion Vector Spinor 1
instance HasFusion Vector Vector 1

instance HasFusion Spinor Spinor 2
instance HasFusion Spinor Vector 2
instance HasFusion Vector Spinor 2
instance HasFusion Vector Vector 2

instance HasFusion Spinor Spinor 3
instance HasFusion Spinor Vector 3
instance HasFusion Vector Spinor 3
instance HasFusion Vector Vector 3

instance HasFusion Spinor Spinor 4
instance HasFusion Spinor Vector 4
instance HasFusion Vector Spinor 4
instance HasFusion Vector Vector 4
