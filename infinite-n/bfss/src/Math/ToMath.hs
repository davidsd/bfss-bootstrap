{-# LANGUAGE DefaultSignatures  #-}
{-# LANGUAGE DerivingStrategies #-}

-- | Printing for Mathematica.
module Math.ToMath
  ( ToMath(..)
  , showRationalStandard
  ) where

import Bootstrap.Math.FreeVect   (FreeVect)
import Bootstrap.Math.FreeVect   qualified as FreeVect
import Bootstrap.Math.MonoidRing (MonoidRing (..))
import Data.List                 (intercalate)
import Data.Map                  (Map)
import Data.Map.Strict           qualified as Map
import Data.Matrix               (Matrix)
import Data.Matrix               qualified as Matrix
import Data.Ratio                qualified as Ratio
import Data.Text                 (Text)

class ToMath a where
  toMath :: a -> String
  default toMath :: Show a => a -> String
  toMath = show

braced :: String -> String
braced str = "{" <> str <> "}"

instance ToMath Int
instance ToMath Double
instance ToMath Text

instance ToMath a => ToMath [a] where
  toMath xs = braced $ intercalate "," (map toMath xs)

instance (ToMath a, ToMath b) => ToMath (a, b) where
  toMath (x, y) = braced $ toMath x <> "," <> toMath y

instance (ToMath a, ToMath b) => ToMath (Either a b) where
  toMath (Left x)  = toMath x
  toMath (Right y) = toMath y

instance ToMath a => ToMath (Matrix a) where
  toMath = toMath . Matrix.toLists

instance ToMath Rational where
  toMath = showRationalStandard

-- | A fraction with a slash, and a whole number without one.
showRationalStandard :: Rational -> String
showRationalStandard q
  | d == 1    = show n
  | otherwise = show n ++ "/" ++ show d
  where
    n = Ratio.numerator q
    d = Ratio.denominator q

newtype ShowViaMath a = MkShowViaMath a
  deriving newtype (Eq, Ord, Num)

instance ToMath a => Show (ShowViaMath a) where
  show (MkShowViaMath x) = toMath x

instance (ToMath b, ToMath k, Eq k, Num k) => ToMath (FreeVect b k) where
  toMath v = case map renderTerm (FreeVect.toList v) of
    []           -> "0"
    term : terms -> term <> concatMap renderRest terms
    where
      renderRest ('-' : term) = " - " <> term
      renderRest term         = " + " <> term

      renderTerm (basis, coeff)
        | basisStr == "1" = coeffStr
        | coeff == 1      = basisStr
        | coeff == -1     = "-" <> basisStr
        | otherwise       = coeffStr <> " " <> basisStr
        where
          basisStr = toMath basis
          coeffStr = toMath coeff

instance (ToMath b, ToMath k, Eq k, Num k) => ToMath (MonoidRing b k) where
  toMath (MkMonoidRing v) = toMath v

instance (ToMath a, ToMath b) => ToMath (Map a b) where
  toMath m = braced $ intercalate ", " $ do
    (x,y) <- Map.toList m
    pure $ toMath x <> " -> " <> toMath y
