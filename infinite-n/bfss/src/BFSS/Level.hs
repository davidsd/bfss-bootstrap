{-# OPTIONS_GHC -Wno-identities #-} -- The derived Integral has a toInteger at Integer.
{-# LANGUAGE DataKinds         #-}
{-# LANGUAGE DerivingStrategies #-}
{-# LANGUAGE OverloadedStrings #-}
{-# LANGUAGE TypeFamilies      #-}
{-# LANGUAGE TypeOperators     #-}

-- | The level of a bootstrap problem, and the operators that its positive
-- matrices are made of.
module BFSS.Level
  ( Level (..)
  , levelSlug
  , matrixOpsForLevel
  , adjointOpsLevel
  , adjointMatrixOpsForLevel
  ) where

import BFSS.Op           (Op, openOpsUpToLevel)
import Bootstrap.Math.HalfInteger (HalfInteger)
import Data.Aeson        (FromJSON, ToJSON)
import Data.Binary       (Binary)
import Data.Map.Strict   (Map)
import Data.MemoTrie     (HasTrie (..))
import Data.Store        (Store)
import Data.String       (fromString)
import GHC.Generics      (Generic)
import Hyperion.OsString (OsString)
import Math.Bn.Weight    (Weight)

-- | The level of a bootstrap problem, and of the parts of its solutions,
-- which are kept level by level: a whole number. An operator's level is a
-- half integer ('BFSS.Tr.opLevel').
newtype Level = MkLevel Integer
  deriving stock Generic
  deriving newtype (Eq, Ord, Enum, Num, Real, Integral, Show, Binary, Store, ToJSON, FromJSON)

-- | Memoization on a level, keyed by its integer.
instance HasTrie Level where
  newtype (Level :->: a) = LevelTrie (Integer :->: a)
  trie f = LevelTrie (trie (f . MkLevel))
  untrie (LevelTrie t) (MkLevel l) = untrie t l
  enumerate (LevelTrie t) = [ (MkLevel l, a) | (l, a) <- enumerate t ]

levelSlug :: Level -> OsString
levelSlug level = fromString $ "level_" <> show level

-- | Operators whose inner products form positive matrices at the given level.
matrixOpsForLevel :: Level -> Map (Weight 4) [Op]
matrixOpsForLevel level = openOpsUpToLevel (fromIntegral level / 2)

-- | The highest level of the operators psi whose matrix of expectation values
-- of H is formed. We write H=Q^2 and form the matrix by taking an inner
-- product of (Q psi) with (Q psi'). Thus, level(psi) + level Q <= l/2.
adjointOpsLevel :: Level -> HalfInteger
adjointOpsLevel level = fromIntegral level / 2 - 1 / 2

-- | The operators up to 'adjointOpsLevel'.
adjointMatrixOpsForLevel :: Level -> Map (Weight 4) [Op]
adjointMatrixOpsForLevel level = openOpsUpToLevel (adjointOpsLevel level)
