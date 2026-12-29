{-# LANGUAGE BangPatterns #-}

-- | 'FreeVect' operations specialized to 'Rational' coefficients.
--
-- These are drop-in replacements for their counterparts in
-- "Bootstrap.Math.FreeVect", returning identical values. They exist purely for
-- speed, and are meant to be imported qualified:
--
-- @
-- import Math.FreeVectRational qualified as VectQ
-- ... VectQ.mapTerms f v
-- @
--
-- == Why
--
-- GHC's 'Rational' normalizes after every single operation:
--
-- @
-- (x:%y) + (x':%y') = reduce (x*y' + x'*y) (y*y')
-- (x:%y) * (x':%y') = reduce (x*x')        (y*y')
-- @
--
-- and @reduce@ is a gcd. The general 'Bootstrap.Math.FreeVect.evalFreeVect'
-- scales each of @m@ contributions to an output basis element (one reduce
-- each) and then sums them pairwise (@m-1@ more), so producing one coefficient
-- costs @2m-1@ gcds where the mathematics needs 1 -- only the final value has
-- to be in lowest terms.
--
-- In the positivity matrices of the large levels that gcd is most of the
-- time. Accumulating unreduced and normalizing once is about 8 times faster
-- there, with the same result.
module Math.FreeVectRational
  ( mapTerms
  ) where

import Bootstrap.Math.FreeVect (FreeVect)
import Bootstrap.Math.FreeVect qualified as FreeVect
import Data.Map.Strict         (Map)
import Data.Map.Strict         qualified as Map
import Data.Ratio              (denominator, numerator, (%))
import Prelude                 hiding (sum)

-- | Specialization of 'Bootstrap.Math.FreeVect.evalFreeVect' (exposed as
-- @BFSS.Util.mapTerms@) to 'Rational', normalizing each output coefficient
-- once instead of @2m-1@ times.
--
-- Numerically identical to the general version: same value, in lowest terms,
-- with zero coefficients dropped by 'FreeVect.fromMap'.
mapTerms
  :: (Ord b2)
  => (b1 -> FreeVect b2 Rational)
  -> FreeVect b1 Rational
  -> FreeVect b2 Rational
mapTerms f v = FreeVect.fromMap $ Map.map sumUnreduced $ collectUnreduced f v

-- | Gather every contribution to each output basis element as an unreduced
-- @(numerator, denominator)@ pair. Performs no gcd.
collectUnreduced
  :: (Ord b2)
  => (b1 -> FreeVect b2 Rational)
  -> FreeVect b1 Rational
  -> Map b2 [(Integer, Integer)]
collectUnreduced f v =
  Map.fromListWith (++)
    [ (b2, [(numerator c * numerator d, denominator c * denominator d)])
    | (b1, c) <- FreeVect.toList v
    , (b2, d) <- FreeVect.toList (f b1)
    ]

-- | Sum a bucket of unreduced fractions, normalizing exactly once.
--
-- Uses a common denominator via 'lcm' rather than the naive product of
-- denominators. The naive form grows denominators multiplicatively, and
-- the cost grows with the size of the numbers, so it would trade gcds for
-- equally expensive multiplications. The gcds inside 'lcm' run on denominators alone,
-- which are far smaller than the cross-multiplied numerators @reduce@ sees,
-- and vanish entirely when a bucket's denominators agree.
sumUnreduced :: [(Integer, Integer)] -> Rational
sumUnreduced []       = 0
sumUnreduced [(n, d)] = n % d          -- singleton: nothing to defer
sumUnreduced pairs@((_, d0) : rest)
  -- Fast path. When a bucket's denominators already agree, the lcm is d0 and
  -- every (den `quot` q) is 1, so the whole thing collapses to summing
  -- numerators. The scan costs little: comparing Integers is far cheaper than
  -- their gcd.
  | all ((== d0) . snd) rest = foldl' (\acc (p, _) -> acc + p) 0 pairs % d0
  | otherwise                = sumViaLcm pairs

-- | General case: common denominator via 'lcm', one normalization at the end.
--
-- Deliberately a separate binding rather than a @where@ group shared with the
-- fast path: a bang pattern in @where@ is forced on entry to the function
-- body, which would compute the lcm even when the fast path is taken.
sumViaLcm :: [(Integer, Integer)] -> Rational
sumViaLcm pairs = num % den
  where
    !den = foldl' (\acc (_, q) -> lcm acc q) 1 pairs
    !num = foldl' (\acc (p, q) -> acc + p * (den `quot` q)) 0 pairs
