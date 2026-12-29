-- | Three small functions that many modules use.
module BFSS.Util
  ( foldMapM
  , countSeq
  , mapTerms
  ) where

import Bootstrap.Math.FreeVect    (FreeVect)
import Bootstrap.Math.FreeVect    qualified as FreeVect
import Bootstrap.Math.VectorSpace qualified as VS
import Data.Foldable              qualified as Foldable
import Data.Monoid                (Ap (..))
import Data.Sequence              (Seq)

foldMapM :: (Applicative m, Foldable t, Monoid b) => (a -> m b) -> t a -> m b
foldMapM f = getAp <$> foldMap (Ap . f)

countSeq :: (a -> Bool) -> Seq a -> Int
countSeq p =
  Foldable.foldl' (\acc x -> if p x then acc + 1 else acc) 0

-- | Replaces every basis element of a linear combination by a vector.
mapTerms
  :: (VS.VectorSpace v, VS.IsBaseField v k)
  => (b -> v k)
  -> FreeVect b k
  -> v k
mapTerms = FreeVect.evalFreeVect
