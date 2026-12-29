{-# LANGUAGE GeneralizedNewtypeDeriving #-}
{-# LANGUAGE LambdaCase                 #-}
{-# OPTIONS_GHC -fplugin=Hyperion.Static.Plugin #-}
{-# LANGUAGE ApplicativeDo              #-}
{-# LANGUAGE DataKinds                  #-}
{-# LANGUAGE DeriveAnyClass             #-}
{-# LANGUAGE DerivingStrategies         #-}
{-# LANGUAGE DerivingVia                #-}
{-# LANGUAGE DuplicateRecordFields      #-}
{-# LANGUAGE NoFieldSelectors           #-}
{-# LANGUAGE OverloadedRecordDot        #-}
{-# LANGUAGE OverloadedStrings          #-}
{-# LANGUAGE ScopedTypeVariables        #-}
{-# LANGUAGE StandaloneDeriving         #-}
{-# LANGUAGE StaticPointers             #-}
{-# LANGUAGE TypeFamilies               #-}
{-# LANGUAGE UndecidableInstances       #-}

-- | The kinematic stage of a build: the tasks that compute the kinematic
-- solution ("BFSS.KinematicSolution") level by level. What "kinematic"
-- means here is explained at the top of that module: the relations among
-- singlet correlators that hold one operator at a time (cyclicity and charge
-- conjugation), solved one orbit at a time, an orbit being the operators whose
-- letter strings are rotations or reversals of one another.
--
-- Three kinds of task, none of which adds tasks.
--
-- * A relation chunk ('KinematicRelationsChunkKey') reads nothing. It
--   computes the relations of a slice of one orbit's equations and writes
--   them.
--
-- * A group task ('KinematicGroupKey'), one per orbit, reads the orbit's
--   relation chunks and the kinematic solution three levels down (the
--   knowns). It solves the orbit's relations and writes the orbit's part of
--   the level's solution.
--
-- * A shard task ('KinematicShardKey'), one per shard of the level
--   ("BFSS.Shard": a run of consecutive orbits of about equal operator
--   count), reads the groups of its orbits and writes their union: the part of the
--   level's kinematic solution that those orbits contribute. The shards
--   are what a build keeps; there is no file holding a whole level, so
--   that a task can read only the orbits it needs
--   ('BFSS.Shard.shardedLevels'). The
--   lower levels a task needs whole are joined with
--   'fetchKinematicSolutionUpTo'.
--
-- The relations are computed in slices rather than an orbit at a time
-- because orbits differ in size by a factor of a thousand (at level 11
-- from a few operators to 9450, at level 13 up to 124740) and computing the
-- relations is where the time goes, so a task per orbit would take as long
-- as the largest orbit (hours of one core at level 11, days at level 13)
-- while the other cores idle. A slice is a fixed number of equations
-- ('KinematicRelationsChunkSize'), so every relation task is bounded and
-- the slices of one orbit run in parallel; solving an orbit's relations
-- together is quick by comparison.
module BFSS.Build.KinematicSolution
  ( KinematicRelationsChunk (..)
  , KinematicRelationsChunkKey (..)
  , KinematicRelationsChunkSize (..)
  , KinematicEquationKind (..)
  , chargeConjugationChunkSize
  , KinematicGroupKey (..)
  , KinematicGroupSolution (..)
  , KinematicShardKey (..)
  , KinematicShardSolution (..)
  , kinematicShardKeys
  , kinematicShardKeysUpTo
  , fetchKinematicSolutionUpTo
    -- * The kinematic files a task reads by shard
  , kinematicShardKeyOf
  , topLevelKinematicKeys
  , lowerLevelKinematicKeys
  , readKinematicShard
  , readKinematicShards
  , kinematicRelationsChunkKeys
  , kinematicRelationsChunkEquations
  ) where

import BFSS.Build.KeyPath        (KeyPath (..), readValueAt)
import BFSS.Build.Estimates      (BuildTask (..), kinematicGroupMaxThreads,
                                  kinematicGroupMinThreads)
import BFSS.ToRelativePath       (ToRelativePath (..))
import BFSS.KinematicSolution    (KinematicEquation (..), KinematicSolution (..),
                                  kinematicEquation, kinematicEquationGroup,
                                  kinematicEquationGroupSizeBound,
                                  normalizeDoubleTrace, solveKinematicEquations)
import BFSS.Level                (Level, levelSlug)
import BFSS.Op                   (orbitSlug, StringDihedralOrbit (..),
                                  countSingletOps)
import BFSS.Shard                (Shard (..), shardSlug, shardOrbits, shardedLevels,
                                  shardsAtLevel)
import BFSS.Tr                   (MultiTr, Tr, TracePolynomial)
import BFSS.Util                 (foldMapM)
import Bootstrap.Build           (Fetches (..))
import Bootstrap.Math.FreeVect   (FreeVect)
import Data.Aeson                (ToJSON)
import Data.Binary               (Binary)
import Control.Exception         (evaluate)
import Data.Map.Strict           (Map)
import Data.Map.Strict           qualified as Map
import Data.Store                (Store)
import Data.String               (fromString)
import GHC.Generics              (Generic)
import Hyperion                  (Static (..))
import Hyperion.OsPath           ((<.>), (</>))
import Hyperion.Scheduler        (ComputeValue (..), DepKeys, FetchesKey,
                                  FetchesKeys, NumCPUs,
                                  TaskKey (..), ToFileStatKey, ReadValue (..), SaveValue (..), ValueType)
import LazilyDecodedMap          (LazilyDecodedMap (..))
import SparseRREF.SparseMatrix   (Threads (..))

---------- The shards of a level's solution ----------

-- | One shard of a level's kinematic solution: for a level @MkLevel l@ the
-- orbits of 'BFSS.Shard.Shard' @l index@.
data KinematicShardKey = MkKinematicShardKey
  { level :: Level
  , index :: Int
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON, Static Binary, Static TaskKey, ReadValue, SaveValue, ToFileStatKey)

-- | The part of a level's kinematic solution that one shard's orbits
-- contribute: the solved relations of those orbits, and nothing from other
-- levels.
newtype KinematicShardSolution = MkKinematicShardSolution { solution :: KinematicSolution }
  deriving newtype (Eq, Ord, Show, Binary, Semigroup, Monoid)
  -- Stored value by value, so that a reader decodes only the pivots it
  -- looks up ("LazilyDecodedMap").
  deriving Store via LazilyDecodedMap Tr TracePolynomial

type instance ValueType KinematicShardKey = KinematicShardSolution

-- | The shards of a level, in order; none for a level with no orbits.
kinematicShardKeys :: Level -> [KinematicShardKey]
kinematicShardKeys level
  | level <= 0 = []
  | otherwise  = [ MkKinematicShardKey level shard.index | (shard, _) <- shardsAtLevel level ]

-- | The orbits of a shard.
kinematicShardOrbits :: KinematicShardKey -> [StringDihedralOrbit]
kinematicShardOrbits key = shardOrbits (MkShard key.level key.index)

-- | The shards of every level up to the given one: the whole kinematic
-- solution a build of that level uses, in pieces.
kinematicShardKeysUpTo :: Level -> [KinematicShardKey]
kinematicShardKeysUpTo level = concatMap kinematicShardKeys [1 .. level]

-- | The whole kinematic solution up to a level, every shard read and joined.
--
-- AVOID at the top levels of a build. Joining every shard rebuilds in
-- memory the whole solution that the shards exist to spare (35 GB at
-- level 12 by the estimates) and makes every shard a dependency of the
-- caller. Its proper uses are the lower levels a task needs whole, which
-- are small (two levels below the top they are a twentieth of the bytes),
-- the tests, and the command-line tools.
fetchKinematicSolutionUpTo
  :: (Applicative m, FetchesKey KinematicShardKey m)
  => Level
  -> m KinematicSolution
fetchKinematicSolutionUpTo level = foldMapM fetchShard (kinematicShardKeysUpTo level)
  where
    fetchShard key = do
      shard :: KinematicShardSolution <- fetch key
      pure shard.solution

---------- The kinematic files a task reads by shard ----------
--
-- The rule is 'BFSS.Shard.shardedLevels': a build reads its top two levels
-- one shard at a time and every level below whole. These name the files
-- and read them.

-- | The kinematic shard file of a shard.
kinematicShardKeyOf :: Shard -> KinematicShardKey
kinematicShardKeyOf shard = MkKinematicShardKey shard.level shard.index

-- | The kinematic shard file of each shard of the sharded levels: what a
-- task that reads by shard may need at the top. A map, which 'BFSS.Build.KeyPath.keyPaths' turns into one of their files.
topLevelKinematicKeys :: Level -> Map Shard KinematicShardKey
topLevelKinematicKeys level = Map.fromList
  [ (shard, kinematicShardKeyOf shard) | l <- shardedLevels level, (shard, _) <- shardsAtLevel l ]

-- | The kinematic shards a task at the level reads whole: every shard of
-- every level below the sharded ones.
lowerLevelKinematicKeys :: Level -> [KinematicShardKey]
lowerLevelKinematicKeys level =
  kinematicShardKeysUpTo (minimum (shardedLevels level) - 1)

-- | Reads one kinematic shard file.
readKinematicShard :: KeyPath KinematicShardKey -> IO KinematicSolution
readKinematicShard file = do
  shard <- readValueAt file
  pure shard.solution

-- | Reads and joins kinematic shard files. The join is built here rather
-- than at its first use, so that its time and memory fall to the reading
-- step and the shards' own maps can be collected.
readKinematicShards :: [KeyPath KinematicShardKey] -> IO KinematicSolution
readKinematicShards files = foldMapM readKinematicShard files >>= evaluate

---------- The relation chunks ----------

-- | How many cyclicity equations a relation chunk holds; a chunk of
-- charge-conjugation equations holds a twentieth as many
-- ('chargeConjugationChunkSize'). A cyclicity equation takes milliseconds
-- (0.04 to 0.1 s at level 13), a charge-conjugation equation some hundreds
-- of times as long: 3 to 9 s for eleven letters at level 11, 14 to 49 s
-- for the long orbits of level 13 (timed 124 at a time on one node, so
-- perhaps a few times less on their own). So the two kinds are sliced
-- separately.
newtype KinematicRelationsChunkSize = MkKinematicRelationsChunkSize Int
  deriving newtype (Eq, Ord, Show, Binary, ToJSON, Num, Static Binary)

-- | The two kinds of equation in an orbit's group, which are sliced
-- separately: the cyclicity equations, and at odd levels the
-- charge-conjugation equations.
data KinematicEquationKind
  = CyclicityEquations
  | ChargeConjugationEquations
  deriving (Eq, Ord, Show, Generic, Binary, ToJSON)

kinematicEquationKind :: KinematicEquation -> KinematicEquationKind
kinematicEquationKind = \case
  CyclicityEquation _         -> CyclicityEquations
  ChargeConjugationEquation _ -> ChargeConjugationEquations

-- | The equations of a charge-conjugation chunk, for a configured chunk
-- size: a twentieth of it, at least one.
chargeConjugationChunkSize :: KinematicRelationsChunkSize -> KinematicRelationsChunkSize
chargeConjugationChunkSize (MkKinematicRelationsChunkSize n) = MkKinematicRelationsChunkSize (max 1 (n `div` 20))

-- | A slice of one orbit's equations of one kind
-- ('BFSS.KinematicSolution.kinematicEquationGroup'), all at the given level:
-- equations @(chunkIndex - 1) * chunkSize@ to @chunkIndex * chunkSize - 1@
-- (counting from 0) of the group's equations of that kind, in the group's
-- order. The slice is spelled out in the key, so a file holds exactly the
-- relations its name says whatever chunk size a resumed run is configured
-- with.
--
-- The level is that of the operators.
data KinematicRelationsChunkKey = MkKinematicRelationsChunkKey
  { level      :: Level
  , orbit      :: StringDihedralOrbit
  , kind       :: KinematicEquationKind
  , chunkIndex :: Int
  , chunkSize  :: KinematicRelationsChunkSize
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON, Static Binary, Static TaskKey, ReadValue, SaveValue, ToFileStatKey)

-- | The relations of a slice's equations, in the order of the equations.
-- Chunks of one orbit concatenate to the relations of the orbit's group.
newtype KinematicRelationsChunk = MkKinematicRelationsChunk [FreeVect (Either Tr MultiTr) Rational]
  deriving newtype (Eq, Ord, Show, Binary, Store, Semigroup, Monoid)

type instance ValueType KinematicRelationsChunkKey = KinematicRelationsChunk

-- | The equations of the slice.
kinematicRelationsChunkEquations :: KinematicRelationsChunkKey -> [KinematicEquation]
kinematicRelationsChunkEquations key =
  take chunkSize $
  drop ((key.chunkIndex - 1) * chunkSize) $
  filter ((== key.kind) . kinematicEquationKind) $
  kinematicEquationGroup key.orbit
  where
    MkKinematicRelationsChunkSize chunkSize = key.chunkSize

type instance DepKeys KinematicRelationsChunkKey = '[]

instance ComputeValue KinematicRelationsChunkKey where
  computeValue _ _ key = pure $ MkKinematicRelationsChunk $ map kinematicEquation (kinematicRelationsChunkEquations key)

instance TaskKey KinematicRelationsChunkKey where
  type TaskConfig KinematicRelationsChunkKey = KinematicRelationsChunkSize
  type StatKeyOf KinematicRelationsChunkKey = BuildTask
  toStatKey _ key = Just (KinematicRelationsChunk key.level chunkSize)
    where MkKinematicRelationsChunkSize chunkSize = key.chunkSize
  tag _ = Just "KinematicRelationsChunk"

instance ToRelativePath KinematicRelationsChunkKey where
  toRelativePath key =
    "kinematic_relations_chunks"
    </> levelSlug key.level
    </> orbitSlug key.orbit
    </> kindSlug
    </> fromString ("chunk_size_" <> show chunkSize)
    </> fromString ("chunk_" <> show key.chunkIndex)
    <.> "bin"
    where
      MkKinematicRelationsChunkSize chunkSize = key.chunkSize
      kindSlug = case key.kind of
        CyclicityEquations         -> "cyclicity"
        ChargeConjugationEquations -> "charge_conjugation"

---------- The groups ----------

-- | One orbit's relations, solved, at the level of its operators.
data KinematicGroupKey = MkKinematicGroupKey
  { level :: Level
  , orbit :: StringDihedralOrbit
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON, Static Binary, Static TaskKey, ReadValue, SaveValue, ToFileStatKey)

-- | The part of a level's kinematic solution that one orbit contributes.
newtype KinematicGroupSolution = MkKinematicGroupSolution { solution :: KinematicSolution }
  deriving newtype (Eq, Ord, Show, Binary, Store, Semigroup, Monoid)

type instance ValueType KinematicGroupKey = KinematicGroupSolution

-- | The relation chunks of an orbit: its cyclicity equations cut into
-- slices of the configured size and its charge-conjugation equations into
-- slices of 'chargeConjugationChunkSize', in order, the last of each kind
-- shorter. Read in this order the chunks give the group's equations in the
-- group's order, which lists the cyclicity equations first.
kinematicRelationsChunkKeys :: KinematicRelationsChunkSize -> KinematicGroupKey -> [KinematicRelationsChunkKey]
kinematicRelationsChunkKeys chunkSize key =
  chunksOfKind CyclicityEquations chunkSize <> chunksOfKind ChargeConjugationEquations (chargeConjugationChunkSize chunkSize)
  where
    group = kinematicEquationGroup key.orbit
    chunksOfKind kind size@(MkKinematicRelationsChunkSize n) =
      [ MkKinematicRelationsChunkKey
          { level = key.level, orbit = key.orbit, kind = kind, chunkIndex = i, chunkSize = size }
      | i <- [1 .. (numEquations + n - 1) `div` n] ]
      where
        numEquations = length (filter ((== kind) . kinematicEquationKind) group)

type instance DepKeys KinematicGroupKey = '[KinematicRelationsChunkKey, KinematicShardKey]

-- | Reads the orbit's relation chunks and the solution three levels down
-- (every shard of those levels: the lower levels are loaded whole, see
-- 'fetchKinematicSolutionUpTo'); solves the orbit's relations on the
-- threads the scheduler gave the task, and writes the knowns in terms of
-- that solution.
computeKinematicGroup
  :: (Applicative m, FetchesKeys (DepKeys KinematicGroupKey) m)
  => NumCPUs
  -> KinematicRelationsChunkSize
  -> KinematicGroupKey
  -> m KinematicGroupSolution
computeKinematicGroup numCpus chunkSize key = do
  solutionLevelMinus3 <- fetchKinematicSolutionUpTo (key.level - 3)
  MkKinematicRelationsChunk equations <- foldMapM fetch (kinematicRelationsChunkKeys chunkSize key)
  pure $
    MkKinematicGroupSolution $
    normalizeDoubleTrace solutionLevelMinus3 (solveKinematicEquations (NumThreads numCpus) equations)

instance ComputeValue KinematicGroupKey where
  computeValue = computeKinematicGroup

-- | The large groups of a level get several threads for their row
-- reduction, since they set the length of the kinematic stage: at level
-- 12 the group of X^9 Ψ^2 with the fermions apart ran 20 minutes on one
-- thread after every other group was done. The minimum is half the
-- maximum, so that the task waits for that many free CPUs instead of
-- starting on the one that happened to be free, while the scheduler can
-- still share the rest ('kinematicGroupMinThreads').
instance TaskKey KinematicGroupKey where
  type TaskConfig KinematicGroupKey = KinematicRelationsChunkSize
  type StatKeyOf KinematicGroupKey = BuildTask
  toStatKey _ key = Just (KinematicGroup key.level (groupSize key))
  minThreads _ _ key = kinematicGroupMinThreads (groupSize key)
  maxThreads _ _ key = kinematicGroupMaxThreads (groupSize key)
  tag _ = Just "KinematicGroup"

-- | The number of relations of the orbit's group, from the bound.
groupSize :: KinematicGroupKey -> Int
groupSize key = fromInteger (kinematicEquationGroupSizeBound key.orbit)

instance ToRelativePath KinematicGroupKey where
  toRelativePath key =
    "kinematic_groups"
    </> levelSlug key.level
    </> "kinematic_group_" <> orbitSlug key.orbit
    <.> "bin"

---------- The shard task ----------

type instance DepKeys KinematicShardKey = '[KinematicGroupKey]

-- | Reads the solved group of every orbit of the shard that has operators
-- (a lone P has no singlet operator, so no equations and no group) and
-- writes their union.
computeKinematicShard
  :: (Applicative m, FetchesKeys (DepKeys KinematicShardKey) m)
  => KinematicRelationsChunkSize
  -> KinematicShardKey
  -> m KinematicShardSolution
computeKinematicShard _ key = do
  groups :: KinematicGroupSolution <- foldMapM fetchGroup orbitsWithOperators
  pure (MkKinematicShardSolution groups.solution)
  where
    orbitsWithOperators = [ orbit | orbit <- kinematicShardOrbits key, countSingletOps orbit.representative > 0 ]
    fetchGroup orbit = fetch (MkKinematicGroupKey key.level orbit)

instance ComputeValue KinematicShardKey where
  computeValue _ = computeKinematicShard

instance TaskKey KinematicShardKey where
  type TaskConfig KinematicShardKey = KinematicRelationsChunkSize
  type StatKeyOf KinematicShardKey = BuildTask
  toStatKey _ key = Just (KinematicShard key.level)
  tag _ = Just "KinematicShard"

-- | @kinematic_shards/level_N/shard_II_LETTERS.bin@ ('shardSlug').
instance ToRelativePath KinematicShardKey where
  toRelativePath key =
    "kinematic_shards" </> levelSlug key.level </> shardSlug (MkShard key.level key.index) <.> "bin"

