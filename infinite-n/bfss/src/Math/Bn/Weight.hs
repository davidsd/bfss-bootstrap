{-# LANGUAGE GeneralizedNewtypeDeriving #-}
{-# LANGUAGE PatternSynonyms            #-}
{-# LANGUAGE DataKinds          #-}
{-# LANGUAGE DerivingStrategies #-}
{-# LANGUAGE LambdaCase         #-}
{-# LANGUAGE TypeAbstractions   #-}
{-# LANGUAGE TypeApplications   #-}
{-# LANGUAGE TypeFamilies       #-}

-- | Weights of the Lie algebra Bn = so(2n+1), written in the basis of
-- orthogonal unit vectors.
module Math.Bn.Weight
  ( Weight(..)
  , HasWeight(..)
  , dotWeight
  , dimHighestWeightIrrep
  , toNaturalBasis
  , toSimpleRootBasis
  , isPositiveWeight
  , isDominantWeight
  , weightSlug
  ) where

import Data.Store                  (Store)
import Data.Store.Instances       ()
import Bootstrap.Math.HalfInteger (pattern AnInteger)
import Bootstrap.Math.Linear      qualified as Lin
import Bootstrap.Math.VectorSpace qualified as VS
import Data.Aeson                 (FromJSON, ToJSON)
import Data.Binary                (Binary)
import Data.Foldable              qualified as Foldable
import Data.List.Extra            qualified as List
import Data.Matrix.Static         qualified as Static
import Data.MemoTrie              (HasTrie (..))
import Data.Proxy                 (Proxy (..))
import Data.Ratio                 qualified as Ratio
import Data.String                (fromString)
import Data.Vector                qualified as DV
import GHC.TypeNats               (KnownNat, natVal)
import Hyperion.OsString          (OsString)
import Linear.Metric              qualified as Metric
import Linear.V                   (V)
import Linear.V                   qualified as LV
import Math.ToMath                (ToMath (..), showRationalStandard)

newtype Weight n = MkWeight (V n Rational)
  deriving newtype (Eq, Ord, Num, Fractional, Binary, ToJSON)

deriving newtype instance KnownNat n => Store (Weight n)
deriving newtype instance KnownNat n => FromJSON (Weight n)

instance Show (Weight n) where
  show (MkWeight w) = "[" ++ List.intercalate "," (map showRationalStandard (Foldable.toList w)) ++ "]"

instance ToMath (Weight n) where
  toMath (MkWeight w) = "{" ++ List.intercalate "," (map showRationalStandard (Foldable.toList w)) ++ "}"

toNaturalBasis :: Weight n -> V n Rational
toNaturalBasis (MkWeight w) = w

instance KnownNat n => HasTrie (Weight n) where
  newtype (Weight n :->: a) = WeightTrie ([(Integer, Integer)] :->: a)
  trie f = WeightTrie (trie (f . weightFromKey))
  untrie (WeightTrie t) = untrie t . weightToKey
  enumerate (WeightTrie t) =
    [ (weightFromKey xs, a) | (xs, a) <- enumerate t ]

weightToKey :: Weight n -> [(Integer, Integer)]
weightToKey (MkWeight w) = fmap toPair (Foldable.toList w)
  where
    toPair q = (Ratio.numerator q, Ratio.denominator q)

weightFromKey :: forall n . KnownNat n => [(Integer, Integer)] -> Weight n
weightFromKey xs = MkWeight $ Lin.fromRawVector $ DV.fromList $ take dim (fmap toRat xs ++ repeat 0)
  where
    dim = fromIntegral (natVal @n Proxy)
    toRat (num, den)
      | den == 0  = fromIntegral num
      | otherwise = num Ratio.% den

class KnownNat n => HasWeight v n where
  weight :: v n -> Weight n

dotWeight :: KnownNat n => Weight n -> Weight n -> Rational
dotWeight (MkWeight u) (MkWeight v) = u `Metric.dot` v

-- | The dimension of the finite dimensional irrep with the given highest
-- weight. (This function only makes sense for dominant integral weights.) See
-- for example equation 3.59 in https://arxiv.org/pdf/1809.05111.
dimHighestWeightIrrep :: forall n . KnownNat n => Weight n -> Rational
dimHighestWeightIrrep (MkWeight w) = leadingFactor * pairFactor
  where
    ms = Foldable.toList w
    ps = zipWith (\m i -> m + fromIntegral i - 1/2) (reverse ms) [1 :: Int ..]
    qs = [fromIntegral i - 1/2 | i <- [1 .. nn]]

    leadingFactor = product (zipWith (/) ps qs)
    pairFactor = product
      [ (p_j ^ (2 :: Int) - p_i ^ (2 :: Int)) / (q_j ^ (2 :: Int) - q_i ^ (2 :: Int))
      | (p_i, q_i, i) <- zip3 ps qs [1 :: Int ..]
      , (p_j, q_j, j) <- zip3 ps qs [1 :: Int ..]
      , i < j
      ]

    nn = fromIntegral @_ @Int (natVal @n Proxy)

listPartialSums :: Num a => [a] -> [a]
listPartialSums []     = []
listPartialSums (x:xs) = x : map (+ x) (listPartialSums xs)

partialSums :: (KnownNat n, Num a) => V n a -> V n a
partialSums = Lin.fromRawVector . DV.fromList . listPartialSums . Foldable.toList . LV.toVector

toSimpleRootBasis :: KnownNat n => Weight n -> V n Rational
toSimpleRootBasis (MkWeight v) = partialSums v

isPositiveWeight :: KnownNat n => Weight n -> Bool
isPositiveWeight w = all (>= 0) simpleCoords && simpleCoords /= VS.zero
  where
    simpleCoords = toSimpleRootBasis w

fundamentalToNaturalMatrix :: forall n . KnownNat n => Static.Matrix n n Rational
fundamentalToNaturalMatrix = Static.matrix $ \case
  (i,j)
    | i == nn && j == nn -> 2
    | i == j -> 1
    | i == j-1 -> -1
    | otherwise -> 0
  where
    nn = fromIntegral $ natVal @n Proxy

toFundamentalWeightBasis :: forall n . KnownNat n => Weight n -> V n Rational
toFundamentalWeightBasis = (fundamentalToNaturalMatrix @n Lin..*) . toNaturalBasis

isDominantWeight :: KnownNat n => Weight n -> Bool
isDominantWeight w = all (>= 0) fundCoords
  where
    fundCoords = toFundamentalWeightBasis w

-- | A weight spelled for a path: its entries in the natural basis, joined
-- by underscores, integers as integers and half-integers as decimals.
weightSlug :: Weight n -> OsString
weightSlug lambda =
  fromString $
  List.intercalate "_" [showHalfInteger l | l <- Foldable.toList (toNaturalBasis lambda)]
  where
    showHalfInteger l = case fromRational l of
      AnInteger @Integer n -> show n
      h                    -> show (realToFrac @_ @Double h)
