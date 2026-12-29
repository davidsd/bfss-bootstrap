{-# LANGUAGE DataKinds            #-}
{-# LANGUAGE DerivingStrategies   #-}
{-# LANGUAGE TypeApplications     #-}
{-# LANGUAGE TypeFamilies         #-}
{-# LANGUAGE UndecidableInstances #-}

-- | The spinor representation of Bn, and gamma matrices as intertwiners. The
-- basis is chosen such that every number is rational.
module Math.Bn.Spinor
  ( Spinor (..)
  , dotSpinor
  , conjugateSpinor
  , gammaVtoSS
  , gammaStoSV
  , dimSpinor
  , gammaMatrix
  ) where

import Bootstrap.Math.FreeVect (FreeVect, mapBasis, (*^))
import Bootstrap.Math.Linear   qualified as Lin
import Data.Aeson              (FromJSON, ToJSON)
import Data.Binary             (Binary)
import Data.List.Extra         qualified as List
import Data.Matrix             (Matrix)
import Data.Matrix             qualified as Matrix
import Data.MemoTrie           (HasTrie (..), memo, memo2)
import Data.Proxy              (Proxy (..))
import Data.Store              (Store)
import Data.Vector             qualified as DV
import GHC.TypeNats            (KnownNat, natVal)
import Math.Bn.Representation  (Generator (..), HasBasis (..),
                                Representation (..), Vector (..),
                                conjugateVector, dotVector, type (⊗) ((:⊗)))
import Math.Bn.Weight          (HasWeight (..), Weight (..))
import Math.Complex            (Complex (..), iComplex, toReal)
import Math.FreeVectUtil       (dotToFreeVect, toSparseMatrix)

sigma1 :: Num a => Matrix a
sigma1 = Matrix.fromLists [[0, 1], [1, 0]]

sigma2 :: Num a => Matrix (Complex a)
sigma2 = Matrix.fromLists [[0, -iComplex], [iComplex, 0]]

iSigma2 :: Num a => Matrix a
iSigma2 = Matrix.fromLists [[0, 1], [-1, 0]]

sigma3 :: Num a => Matrix a
sigma3 = Matrix.fromLists [[1, 0], [0, -1]]

kroneckerProduct :: Num a => Matrix a -> Matrix a -> Matrix a
kroneckerProduct m1 m2 =
  Matrix.flatten $
    fmap (\x -> Matrix.scaleMatrix x m2) m1

dimSpinor :: Int -> Int
dimSpinor d = 2 ^ (d `div` 2)

gammaMatrix :: Int -> Int -> Matrix (Complex Rational)
gammaMatrix = memo2 gammaMatrix'
  where
    gammaMatrix' 1 1 = Matrix.identity 1
    gammaMatrix' d i
      | even d && i == d = kroneckerProduct sigma2 (Matrix.identity (dimSpinor (d - 2)))
      | even d = kroneckerProduct sigma1 (gammaMatrix (d - 1) i)
      | odd d && i == d = kroneckerProduct sigma3 (Matrix.identity (dimSpinor (d - 2)))
      | otherwise = gammaMatrix (d - 1) i

-- | We know Gamma(v) is real for weight vectors v, so we can use toReal here.
gammaVector :: forall n . KnownNat n => Vector n -> Matrix Rational
gammaVector = fmap toReal . g
  where
    g (MkVector i)
      | i > 0 = gammaMatrix d (2 * i - 1) - Matrix.scaleMatrix iComplex (gammaMatrix d (2 * i))
      | i < 0 = gammaMatrix d (2 * (-i) - 1) + Matrix.scaleMatrix iComplex (gammaMatrix d (2 * (-i)))
      | otherwise = gammaMatrix d d
    d = 2 * fromIntegral (natVal @n Proxy) + 1

spinorBilinearPairingMatrix :: Int -> Matrix Rational
spinorBilinearPairingMatrix = memo go
  where
    go 0 = Matrix.identity 1
    go n =
      kroneckerProduct
        (if odd n then iSigma2 else sigma3)
        (spinorBilinearPairingMatrix (n - 1))

-- | The complex-bilinear pairing between two spinors.
dotSpinor :: forall n . KnownNat n => Spinor n -> Spinor n -> Rational
dotSpinor (MkSpinor i) (MkSpinor j) = spinorBilinearPairingMatrix nn Matrix.! (i, j)
  where
    nn = fromIntegral (natVal @n Proxy)

-- | Because the hermitian form on Spinor's in our basis is just the identity
-- matrix, the complex-conjugation map is equal to the bilinear pairing matrix.
conjugateSpinor :: forall n . KnownNat n => Spinor n -> FreeVect (Spinor n) Rational
conjugateSpinor (MkSpinor i) =
  dotToFreeVect basis (Matrix.getCol i (spinorBilinearPairingMatrix nn))
  where
    nn = fromIntegral (natVal @n Proxy)

newtype Spinor n = MkSpinor Int
  deriving (Eq, Ord, Enum)
  deriving newtype (Binary, Store, ToJSON, FromJSON)

instance Show (Spinor n) where
  show (MkSpinor i) = "s[" <> show i <> "]"

instance KnownNat n => Bounded (Spinor n) where
  minBound = MkSpinor 1
  maxBound = MkSpinor $ dimSpinor $ fromIntegral $ 2 * (natVal @n Proxy) + 1

instance HasTrie (Spinor n) where
  newtype (Spinor n :->: a) = SpinorTrie (Int :->: a)
  trie f = SpinorTrie (trie (f . MkSpinor))
  untrie (SpinorTrie t) (MkSpinor i) = untrie t i
  enumerate (SpinorTrie t) =
    [ (MkSpinor i, a) | (i, a) <- enumerate t ]

instance KnownNat n => HasBasis (Spinor n) where
  basis = List.enumerate

instance KnownNat n => Representation Spinor n where
  generatorAction = memo2 go
    where
      go (MkGenerator u v) (MkSpinor i) =
        dotToFreeVect basis (Matrix.getCol i mat)
        where
          mat =
            Matrix.scaleMatrix (1 / 4) $
              gammaVector u * gammaVector v - gammaVector v * gammaVector u

indexToSpinorWeights :: Int -> Int -> [Rational]
indexToSpinorWeights 1 i
  | even i = [1 / 2]
  | otherwise = [-1 / 2]
indexToSpinorWeights n i =
  indexToSpinorWeights (n - 1) i
    ++ if
         2 ^ (n - 2) < i `mod` 2 ^ n
           && i `mod` 2 ^ n <= 3 * 2 ^ (n - 2)
         then [1 / 2]
         else [-1 / 2]

instance KnownNat n => HasWeight Spinor n where
  weight = memo weight'
    where
      weight' (MkSpinor i) =
        MkWeight $
          Lin.fromRawVector $
            DV.fromList $
              indexToSpinorWeights (fromIntegral (natVal @n Proxy)) i

gammaVtoSS :: forall n . KnownNat n => Vector n -> FreeVect ((Spinor ⊗ Spinor) n) Rational
gammaVtoSS v =
  mapBasis (\(i, j) -> MkSpinor i :⊗ MkSpinor j) $
    toSparseMatrix (gammaVector v * spinorBilinearPairingMatrix nn)
  where
    nn = fromIntegral (natVal @n Proxy)

gammaStoSV :: forall n . KnownNat n => Spinor n -> FreeVect ((Spinor ⊗ Vector) n) Rational
gammaStoSV (MkSpinor i) = sum $ do
  v <- basis
  let vBar = conjugateVector v
  pure $
    (1 / dotVector vBar v) *^
      mapBasis (:⊗ vBar) (dotToFreeVect basis (Matrix.getCol i (gammaVector v)))
