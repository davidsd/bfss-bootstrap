-- | Complex numbers whose parts are of any type of numbers, rational ones too.
module Math.Complex
  ( Complex(..)
  , iComplex
  , toReal
  ) where

-- We need to re-implement complex numbers, since Haskell's standard Complex
-- doesn't allow Complex Rational.
data Complex a = MkComplex a a
  deriving (Eq, Ord, Show)

instance Num a => Num (Complex a) where
  MkComplex x1 y1 + MkComplex x2 y2 = MkComplex (x1 + x2) (y1 + y2)
  MkComplex x1 y1 * MkComplex x2 y2 = MkComplex (x1 * x2 - y1 * y2) (x1 * y2 + x2 * y1)
  fromInteger i = MkComplex (fromInteger i) 0
  negate (MkComplex x y) = MkComplex (-x) (-y)
  abs = error "abs: undefined"
  signum = error "signum: undefined"

instance Fractional a => Fractional (Complex a) where
  recip (MkComplex x y) = MkComplex (x / normSq) (-y / normSq)
    where
      normSq = x * x + y * y
  fromRational r = MkComplex (fromRational r) 0

-- | The square-root of -1
iComplex :: Num a => Complex a
iComplex = MkComplex 0 1

-- | Convert a Complex with zero imaginary part to a real. Throws an error if
-- the imaginary part is nonzero.
toReal :: (Eq a, Num a) => Complex a -> a
toReal (MkComplex x y)
  | y == 0 = x
  | otherwise = error "Complex number encountered"
