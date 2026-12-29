{-# LANGUAGE DataKinds       #-}
{-# LANGUAGE StaticPointers  #-}
{-# LANGUAGE TypeFamilies    #-}
{-# OPTIONS_GHC -Wno-orphans #-}
{-# OPTIONS_GHC -fplugin=Hyperion.Static.Plugin #-}

-- | Instances that neither the package of the class nor that of the type has.
module BFSS.Orphans () where

import Bootstrap.Math.FreeVect    (FreeVect)
import Bootstrap.Math.HalfInteger (HalfInteger (..))
import Data.Aeson                 (FromJSON (..), FromJSONKey (..), ToJSON (..),
                                   ToJSONKey (..))
import Data.Binary                (Binary)
import Data.MemoTrie              (HasTrie (..))
import Data.MultiSet              (MultiSet)
import Data.MultiSet              qualified as MultiSet
import Hyperion                   (Static (..))

instance HasTrie HalfInteger where
  newtype (HalfInteger :->: a) = HalfIntegerTrie (Integer :->: a)
  trie f = HalfIntegerTrie (trie (f . HalfInteger))
  untrie (HalfIntegerTrie t) = untrie t . twice
  enumerate (HalfIntegerTrie t) =
    [ (HalfInteger i, a) | (i, a) <- enumerate t ]

instance (Ord a, ToJSON a) => ToJSON (MultiSet a) where
  toJSON = toJSON . MultiSet.toOccurList

instance (Ord a, FromJSON a) => FromJSON (MultiSet a) where
  parseJSON v =
    MultiSet.fromOccurList <$> parseJSON v

instance (Ord a, ToJSON a) => ToJSONKey (MultiSet a)
instance (Ord a, FromJSON a) => FromJSONKey (MultiSet a)

-- A key or a value that is sent to a worker derives @Static Binary@, which asks
-- the same of its fields. The second is for the coefficients: a 'Rational' is
-- a ratio of 'Integer's, and a ratio is 'Binary' if its numbers are
-- 'Integral'.

deriving instance Static (Binary (FreeVect a b))

deriving instance Static (Integral Integer)
