{-# LANGUAGE DataKinds        #-}
{-# LANGUAGE TypeApplications #-}

-- | Small functions on vectors: those of a fixed length (@V n@) and the
-- linear combinations of a basis ('FreeVect').
module Math.FreeVectUtil
  ( generateV
  , kroneckerDelta
  , basisVector
  , liftActionFreeVect
  , dotFreeVect
  , dotToFreeVect
  , toSparseMatrix
  , selectIndependent
  ) where

import Bootstrap.Math.FreeVect    (FreeVect, (*^))
import Bootstrap.Math.FreeVect    qualified as FreeVect
import Bootstrap.Math.Linear      qualified as Lin
import Bootstrap.Math.VectorSpace qualified as VS
import Data.Foldable              qualified as Foldable
import Data.Map.Strict            qualified as Map
import Data.Matrix                (Matrix)
import Data.Matrix                qualified as Matrix
import Data.Proxy                 (Proxy (..))
import Data.Vector                qualified as Vector
import GHC.TypeNats               (KnownNat, natVal)
import Linear.V                   (V)

generateV :: forall n a . KnownNat n => (Int -> a) -> V n a
generateV f = Lin.fromRawVector $ Vector.generate (fromIntegral (natVal @n Proxy)) f

kroneckerDelta :: (Eq b, Num a) => b -> b -> a
kroneckerDelta i j
  | i == j    = 1
  | otherwise = 0

basisVector :: forall n a . (KnownNat n, Num a) => Int -> V n a
basisVector i = generateV (kroneckerDelta i)

liftActionFreeVect
  :: (Num k, Eq k, Ord b3)
  => (b1 -> b2 -> FreeVect b3 k)
  -> FreeVect b1 k
  -> FreeVect b2 k
  -> FreeVect b3 k
liftActionFreeVect f v1 v2 = VS.sum $ do
  (b1, k1) <- FreeVect.toList v1
  (b2, k2) <- FreeVect.toList v2
  pure $ (k1 * k2) *^ f b1 b2

dotFreeVect :: Num k => (b1 -> b2 -> k) -> FreeVect b1 k -> FreeVect b2 k -> k
dotFreeVect f v1 v2 = sum $ do
  (b1, k1) <- FreeVect.toList v1
  (b2, k2) <- FreeVect.toList v2
  pure $ k1 * k2 * f b1 b2

dotToFreeVect :: (Ord a, Num k, Eq k, Foldable f) => [a] -> f k -> FreeVect a k
dotToFreeVect as ks = FreeVect.fromList $ zip as (Foldable.toList ks)

toSparseMatrix :: (Num a, Eq a) => Matrix a -> FreeVect (Int, Int) a
toSparseMatrix mat
  | cols == 0 = 0
  | otherwise = FreeVect.fromMap $ Map.fromDistinctAscList nonZeroEntries
  where
    cols = Matrix.ncols mat
    nonZeroEntries = Vector.ifoldr' step [] (Matrix.getMatrixAsVector mat)

    step k elt acc
      | elt == 0 = acc
      | otherwise = ((i, j), elt) : acc
      where
        (q, r) = k `quotRem` cols
        i = q + 1
        j = r + 1

-- | Keeps, in order, every item whose vector is linearly independent of the
-- vectors of the items kept before it. The kept vectors are held in echelon
-- form, one row per pivot (the row's largest basis element); a new vector
-- is reduced by the rows until its largest element is not a pivot.
selectIndependent :: Ord b => (v -> FreeVect b Rational) -> [v] -> [v]
selectIndependent vectorOf = go Map.empty
  where
    go _ [] = []
    go rows (item : items) = case reduce rows (vectorOf item) of
      Nothing           -> go rows items
      Just (pivot, row) -> item : go (Map.insert pivot row rows) items
    reduce rows v = case Map.lookupMax (FreeVect.toMap v) of
      Nothing -> Nothing
      Just (b, c) -> case Map.lookup b rows of
        Just row -> reduce rows (v - c *^ row)
        Nothing  -> Just (b, (1 / c) *^ v)
