{-# LANGUAGE DeriveAnyClass      #-}
{-# LANGUAGE LambdaCase          #-}
{-# LANGUAGE DerivingStrategies  #-}
{-# LANGUAGE OverloadedRecordDot #-}
{-# LANGUAGE OverloadedStrings   #-}

-- | Shards: the dihedral orbits of a level cut into consecutive runs of
-- about equal size. A shard is the unit in which the kinematic and
-- dynamical solutions of the large levels are stored and read: a task that rewrites correlators
-- needs, at the top levels, only the orbits of the strings its terms live
-- on, and a solution stored by shard lets it read those and not the rest.
--
-- The orbits of a level are taken in the order of their representatives
-- and cut into runs whose numbers of singlet operators add up to about the
-- same, the number of runs wanted coming from 'shardCount'. An orbit is
-- never split, so a shard holding one huge orbit can exceed the target
-- (level 8 cut into 4: the shard with the 105 operators of X^8 holds 134
-- against a target of 95), and a level may end up with fewer shards than
-- wanted. A level with one shard is a shard that is the whole level.
--
-- Everything here is a function of the level alone, so every process
-- computes the same shards. The operator counts come from
-- 'countSingletOps', a small dynamic programme rather than an enumeration,
-- and the shards of a level are memoized, so the first call at a level
-- costs milliseconds and later calls are lookups.
--
-- The second half of the module is the rule for what a build reads by
-- shard: at a build's top two levels the solutions are read one shard at a
-- time, since that is where nearly all the bytes are (at level 11, 95% of
-- the kinematic solution and 99.8% of the dynamical one are in the top
-- level); below them they are read whole. A term of total level at most
-- the build's has at most one factor at the top two levels, so the shard a
-- term needs is that factor's ('topShardOfTerm').
module BFSS.Shard
  ( Shard (..)
  , shardCount
  , shardsAtLevel
  , shardOrbits
  , shardOfOrbit
  , shardOfString
  , shardSlug
    -- * What a build reads by shard
  , shardedLevels
  , topShardOf
  , topShardOfTerm
  , termsByTopShard
  ) where

import BFSS.Level                 (Level (..))
import BFSS.Op                    (Letter, Op (..), StringDihedralOrbit (..),
                                   countSingletOps, orbitSlug,
                                   stringDihedralOrbit,
                                   stringDihedralOrbitsAtLevel, stringLevel)
import BFSS.Tr                    (MultiTr, multiTrToOps)
import Bootstrap.Math.FreeVect    (FreeVect)
import Bootstrap.Math.FreeVect    qualified as FreeVect
import Bootstrap.Math.HalfInteger qualified as HalfInteger
import Data.Aeson                 (ToJSON)
import Data.Binary                (Binary)
import Data.Map.Strict            (Map)
import Data.Map.Strict            qualified as Map
import Data.Maybe                 (listToMaybe)
import Data.MemoTrie              (memo)
import Data.MultiSet              qualified as MultiSet
import Data.Sequence              (Seq)
import Data.Set                   qualified as Set
import Data.String                (fromString)
import GHC.Generics               (Generic)
import Hyperion.OsString          (OsString)

-- | A shard of a level: the level and the shard's place in the order of
-- representatives, counting from 1.
data Shard = MkShard
  { level :: Level
  , index :: Int
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON)

-- | How many shards a level's orbits are cut into: one through level 9,
-- where a whole solution is small, then doubling to 32 at level 13, where
-- the solutions estimated at 45 GB in all become about 1.5 GB per shard.
shardCount :: Level -> Int
shardCount level
  | level <= 9  = 1
  | level == 10 = 4
  | level == 11 = 8
  | level == 12 = 16
  | otherwise   = 32

-- | The shards of a level with their orbits, in order. Memoized on the
-- level.
shardsAtLevel :: Level -> [(Shard, [StringDihedralOrbit])]
shardsAtLevel = memo $ \level ->
  let
    orbits = Set.toList (stringDihedralOrbitsAtLevel (fromIntegral level))
    counted = [ (orbit, countSingletOps orbit.representative) | orbit <- orbits ]
    wanted = toInteger (shardCount level)
    -- The target size of a shard, rounded up so that there are at most
    -- 'shardCount' shards; at least one operator, for the small levels
    -- whose strings have no singlet operators.
    target = max 1 ((sum (map snd counted) + wanted - 1) `div` wanted)
  in
    zip [ MkShard level i | i <- [1 ..] ] (cutIntoRuns target counted)

-- | Consecutive runs of the list, each closed as soon as the sizes of its
-- members reach the target; the last run holds whatever is left.
cutIntoRuns :: Integer -> [(a, Integer)] -> [[a]]
cutIntoRuns target = go 0 []
  where
    go _ acc [] = [ reverse acc | not (null acc) ]
    go total acc ((x, n) : rest)
      | total + n >= target = reverse (x : acc) : go 0 [] rest
      | otherwise           = go (total + n) (x : acc) rest

-- | The orbits of a shard, in order of their representatives.
shardOrbits :: Shard -> [StringDihedralOrbit]
shardOrbits shard =
  case lookup shard (shardsAtLevel shard.level) of
    Just orbits -> orbits
    Nothing     -> error ("shardOrbits: level " <> show shard.level <> " has no shard " <> show shard.index)

-- | The shard of each orbit of a level. Memoized on the level.
orbitShards :: Level -> Map StringDihedralOrbit Shard
orbitShards = memo $ \level ->
  Map.fromList [ (orbit, shard) | (shard, orbits) <- shardsAtLevel level, orbit <- orbits ]

-- | The shard an orbit belongs to. The orbit's level must be an integer,
-- as the level of any string with singlet operators is (an odd number of
-- fermions makes no singlet).
shardOfOrbit :: StringDihedralOrbit -> Shard
shardOfOrbit orbit =
  case HalfInteger.toInteger (stringLevel orbit.representative) of
    Nothing -> error ("shardOfOrbit: the level of " <> show orbit <> " is not an integer")
    Just level -> case Map.lookup orbit (orbitShards (MkLevel level)) of
      Just shard -> shard
      Nothing    -> error ("shardOfOrbit: " <> show orbit <> " is not an orbit of level " <> show level)

-- | The shard of the orbit a string belongs to.
shardOfString :: Seq Letter -> Shard
shardOfString = shardOfOrbit . stringDihedralOrbit

-- | The file name of a shard: @shard_II_LETTERS@, the shard's index in two
-- digits and the representative of its first orbit, so that a listing
-- reads as letters. Shared by the kinematic and the dynamical shards.
shardSlug :: Shard -> OsString
shardSlug shard = "shard_" <> fromString (twoDigits shard.index) <> "_" <> firstOrbitSlug
  where
    twoDigits n = replicate (2 - length (show n)) '0' <> show n
    firstOrbitSlug = case shardOrbits shard of
      orbit : _ -> orbitSlug orbit
      []        -> "empty"

---------- What a build reads by shard ----------

-- | The levels a build at the given level reads by shard: the top two.
shardedLevels :: Level -> [Level]
shardedLevels level = [max 1 (level - 1) .. level]

-- | The shard of a string at a build level: its orbit's shard when its
-- level is one read by shard, 'Nothing' when its level is read whole.
topShardOf :: Level -> Seq Letter -> Maybe Shard
topShardOf level letters = case HalfInteger.toInteger (stringLevel letters) of
  Just l | MkLevel l `elem` shardedLevels level -> Just (shardOfString letters)
  _                                             -> Nothing

-- | The shard of a product of traces at a build level: that of its factor
-- at a sharded level, of which a term of total level at most the build's
-- has at most one; 'Nothing' when every factor is at a level read whole.
topShardOfTerm :: Level -> MultiTr -> Maybe Shard
topShardOfTerm level term = listToMaybe topShards
  where
    topShards =
      [ shard
      | MkOp letters _ <- MultiSet.toList (multiTrToOps term)
      , Just shard <- [topShardOf level letters] ]

-- | A combination of correlators sorted by the shard of each term, for
-- rewriting one shard at a time.
termsByTopShard :: Level -> FreeVect MultiTr Rational -> Map (Maybe Shard) (FreeVect MultiTr Rational)
termsByTopShard level combination =
  Map.fromListWith (+)
    [ (topShardOfTerm level term, FreeVect.singleton term coefficient)
    | (term, coefficient) <- FreeVect.toList combination ]
