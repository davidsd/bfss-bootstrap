{-# LANGUAGE AllowAmbiguousTypes #-}
{-# LANGUAGE DeriveAnyClass      #-}
{-# LANGUAGE LambdaCase          #-}
{-# LANGUAGE ScopedTypeVariables #-}
{-# LANGUAGE TypeApplications    #-}

-- | How much memory and how many threads each task of a build is given, as
-- formulas of what its key knows: the level, the size of its block, the
-- number of equations in its slice.
--
-- What the numbers do. The scheduler fills a node until the estimates of
-- the tasks running on it add up to the node's memory, and it gives a task a
-- share of the node's CPUs in proportion to its memory estimate, up to the
-- task's maximum. So an estimate that is too high runs fewer tasks at once
-- than the node could hold, and one that is too low lets the node run out of
-- memory, which kills every task on it. On a node with 128 CPUs and 240 GB, a
-- single-thread task estimated at up to 1.9 GB costs nothing: 128 of them
-- fit. Above that the estimate sets how many tasks run at once, so the
-- formulas aim at 1.2 to 1.5 times the largest measured task of the kind.
--
-- What they rest on. A run records the peak memory of every task in
-- @stats/task_records_*.json@ in its work directory. The numbers for levels 9,
-- 10 and 11 were fitted to about 15000 tasks of such runs. Levels 12 and
-- 13 were measured in part. The comment on each formula says so, and calls
-- the rest guesses: extrapolations of the growth from level 9 to 11, not
-- upper bounds. By these formulas the largest blocks of level 13 do not fit
-- in the memory of one node.
--
-- The peak memory of the largest task of each kind, where it was measured:
--
-- > task                               level 9    level 11
-- > positive-matrix chunk              0.19 GB    1.5 GB
-- > block tasks (largest block 25, 123)  0.18 GB    0.6 GB
-- > dynamical-equation chunk           0.21 GB    0.6 GB
-- > dynamical solve                    0.17 GB    0.7 GB
-- > kinematic relation chunk           -          0.07 GB (50 equations)
-- > kinematic group                    -          1.1 GB (9900 equations)
-- > kinematic solution                 0.04 GB    0.5 GB
-- > SDP info                           0.16 GB    0.8 GB
-- > reduction of a bound               0.7 GB     4.4 GB
-- > a worker process before its task   0.04 GB
--
-- At level 12, the largest kinematic group (28820 equations) took 23.6 GB,
-- and the join of the largest kinematic shard 14.2 GB.
module BFSS.Build.Estimates
  ( BuildTask (..)
    -- * Tasks of the kinematic and dynamical stages
  , kinematicGroupMinThreads
  , kinematicGroupMaxThreads
  , dynamicalSolveThreads
    -- * The reduction
  , reductionThreads
  ) where

import BFSS.Level         (Level)
import BFSS.Shard         (shardedLevels)
import Data.Aeson         (FromJSON, ToJSON)
import Data.Time.Clock    (NominalDiffTime)
import GHC.Generics       (Generic)
import Hyperion.Scheduler (IsStatKey (..), MemorySize, NumCPUs,
                           defaultRuntimeEstimate)

-- | What the estimates know about a task of a build: its kind and the
-- numbers its cost depends on. The statistics of a run are recorded by it.
data BuildTask
  = -- | The level and the number of equations.
    KinematicRelationsChunk Level Int
    -- | The level and the number of equations.
  | KinematicGroup Level Int
  | KinematicShard Level
  | DynamicalEquationsChunk Level
  | DynamicalSolution Level
  | PositiveMatrixChunk Level
  | SingletVevMatrix Level
    -- | The level and the size of the block.
  | FinishedBlock Level Int
    -- | The level and the size of the block.
  | BlockSummary Level Int
    -- | The level and the size of the block.
  | BlockChunks Level Int
  | PolySdpInfoFile Level
  | PolySdpInfoJson Level
  | BoundReduction Level
  deriving (Eq, Ord, Show, Generic, ToJSON, FromJSON)

instance IsStatKey BuildTask where
  memoryEstimate task _ = case task of
    KinematicRelationsChunk level numEquations -> kinematicRelationsChunkMemory level numEquations
    KinematicGroup level numEquations          -> kinematicGroupMemory level numEquations
    KinematicShard level                       -> kinematicShardMemory level
    DynamicalEquationsChunk level              -> dynamicalEquationsChunkMemory level
    DynamicalSolution level                    -> dynamicalSolveMemory level
    PositiveMatrixChunk level                  -> positiveMatrixChunkMemory level
    SingletVevMatrix level                     -> singletVevMatrixMemory level
    FinishedBlock level size                   -> blockMemory level size
    BlockSummary level size                    -> blockMemory level size
    BlockChunks level size                     -> blockMemory level size
    PolySdpInfoFile level                      -> polySdpInfoMemory level
    PolySdpInfoJson _                          -> gigabytes 1
    BoundReduction level                       -> reductionMemory level

  runtimeEstimate task inputs = case task of
    KinematicGroup level numEquations -> kinematicGroupRuntime level numEquations
    _                                 -> defaultRuntimeEstimate (memoryEstimate task inputs)

kilobytes, megabytes, gigabytes :: Integer -> MemorySize
kilobytes = fromIntegral . kb
megabytes = fromIntegral . mb
gigabytes = fromIntegral . gb

-- | The same in bytes, for the formulas that divide.
kb, mb, gb :: Integer -> Integer
kb n = n * 1024
mb n = kb (n * 1024)
gb n = mb (n * 1024)

-- | What a worker process takes before it starts on its task: 40 MB
-- measured, with room for the runtime's own growth.
workerBaseline :: MemorySize
workerBaseline = megabytes 256

---------- The solution files a task holds ----------

-- | The kinematic and dynamical shards are stored value
-- by value ("LazilyDecodedMap"): a task that reads one holds the file's bytes
-- and decodes only the values it looks up. So what a task pays for a
-- solution is the bytes of the files it reads plus five times the bytes
-- of the values it decodes (a level-12 kinematic shard decoded whole
-- measured 3.4 to 5.4 times its file). The file sizes below were measured,
-- but for those that are called guesses.
--
-- The kinematic shard files of a level added up: 0.5 MB at level 9, 22 MB
-- at level 10, 20 MB at level 11, 7.0 GB at level 12. The jump at level 12
-- is density, not count. A pivot's value writes an operator on a rotated
-- string in the operators of the representative string; at level 12 the
-- values of the X^9 Ψ^2 orbits have nearly every operator of the orbit in
-- them (137 KB per pivot for 2620 operators), at the odd levels a handful
-- (145 bytes per pivot at level 11). At level 13 they add up to 1.2 GB.
kinematicFileBytes :: Level -> Integer
kinematicFileBytes level
  | level <= 9  = mb 1
  | level <= 11 = mb 25
  | level == 12 = mb 7000
  | otherwise   = mb 1200

-- | The largest kinematic shard file of a level: 10.6 MB of the 4 at level
-- 10, 4.2 MB of the 8 at level 11, 2.09 GB of the 14 at level 12 (median
-- 280 MB). 1.8 GB of the largest is one orbit, X^9 Ψ^2 with the fermions
-- apart, and an orbit is never split, so no finer cut helps. At level 13 the
-- 29 files add up to 1.2 GB, so 1 GB for the largest is a safe guess.
largestKinematicShardFileBytes :: Level -> Integer
largestKinematicShardFileBytes level
  | level <= 9  = mb 1
  | level == 10 = mb 11
  | level == 11 = mb 5
  | level == 12 = mb 2100
  | otherwise   = mb 1000

-- | The dynamical shard files of a level added up: 0.2 MB through level 9,
-- 109 MB at level 10; an odd level has no pivots of its own. At level 10
-- that is five times the kinematic files. The 30 GB for level 12 are a
-- guess.
dynamicalFileBytes :: Level -> Integer
dynamicalFileBytes level
  | level <= 9  = mb 1
  | odd level   = mb 1
  | level == 10 = mb 110
  | otherwise   = mb 30000

-- | The largest dynamical shard file of a level: about 60 MB of the 4 at
-- level 10 (the shards are cut by operator count and the level-10 orbits'
-- bytes are lopsided; not measured shard by shard). Level 12: a guess of
-- 10 GB, a third of the guessed level.
largestDynamicalShardFileBytes :: Level -> Integer
largestDynamicalShardFileBytes level
  | level <= 9  = mb 1
  | odd level   = mb 1
  | level == 10 = mb 60
  | otherwise   = mb 10000

-- | Memory for a shard file a task holds: the file read in and each
-- value's bytes copied out of it as the map is built, so twice the file
-- while it loads, plus the decoded keys.
fileHeldMemory :: Integer -> MemorySize
fileHeldMemory bytes = fromIntegral (bytes * 22 `div` 10)

-- | Memory for values decoded from a file: five times their bytes.
decodedMemory :: Integer -> MemorySize
decodedMemory bytes = fromIntegral (bytes * 5)

-- | The kinematic (dynamical) solution of the levels up to the given one,
-- read whole and taken as decoded in full: what a task holds for the
-- levels below the top two, which every rewriting task reads whole
-- ("BFSS.Shard.shardedLevels").
lowerKinematicMemory, lowerDynamicalMemory :: Level -> MemorySize
lowerKinematicMemory upTo = decodedMemory (sum [ kinematicFileBytes l | l <- [1 .. upTo] ])
lowerDynamicalMemory upTo = decodedMemory (sum [ dynamicalFileBytes l | l <- [1 .. upTo] ])

-- | The largest kinematic (dynamical) shard file among the top two levels
-- of a build at the given level, the levels it reads by shard.
largestTopKinematicShard, largestTopDynamicalShard :: Level -> Integer
largestTopKinematicShard level = maximum [ largestKinematicShardFileBytes l | l <- shardedLevels level ]
largestTopDynamicalShard level = maximum [ largestDynamicalShardFileBytes l | l <- shardedLevels level ]

-- | The values a rewriting task decodes from the top levels' shards.
-- A dynamical-equation chunk of level 12 reads 1000 to 5400 pivots, 2 to
-- 36 MB of value bytes, in 3 to 7 of the 14 shards. For a positive-matrix
-- chunk, which was not measured, the same is a guess.
touchedValuesMemory :: Level -> MemorySize
touchedValuesMemory level
  | level <= 11 = megabytes 128
  | level == 12 = megabytes 512
  | otherwise   = gigabytes 1

---------- The kinematic stage ----------

-- | A chunk of the kinematic relations, given the level and how many
-- equations it computes. One relation on disk is 1 KB at level 9 and 3 KB
-- at level 11 (7 KB for the dearest orbit, @P X^9@); in memory some ten
-- times that. A chunk of 50 such relations measured 0.07 GB at level 11.
kinematicRelationsChunkMemory :: Level -> Int -> MemorySize
kinematicRelationsChunkMemory level chunkSize =
  workerBaseline + fromIntegral chunkSize * relationMemory
  where
    relationMemory
      | level <= 9  = kilobytes 16
      | level <= 11 = kilobytes 64
      | level == 12 = kilobytes 128
      | otherwise   = kilobytes 256

-- | The task that solves one orbit's group, given how many equations the
-- group has: the relations read from the chunks plus the row reduction's
-- working space and the solved values. The largest level-11 group, 9900
-- equations of the @P X^9@ orbit, measured 1.1 GB, 110 KB per equation.
-- At level 12 the values are dense (see 'kinematicFileBytes'): the group
-- of @X^9 Ψ^2@ with the fermions apart, 28820 equations, measured 23.6 GB
-- and 20 minutes, 820 KB per equation, and the next, 14.5 GB. At level 13,
-- which is odd and sparse again, 512 KB per equation is a guess. Its largest
-- group has about 130000 equations, so 64 GB.
kinematicGroupMemory :: Level -> Int -> MemorySize
kinematicGroupMemory level numEquations =
  workerBaseline + fromIntegral numEquations * perEquation
  where
    perEquation
      | level <= 9  = kilobytes 32
      | level <= 11 = kilobytes 128
      | level == 12 = megabytes 1
      | otherwise   = kilobytes 512

-- | Threads for the group task: at most one per thousand relations, up
-- to 32, and at least half that. The few large groups of a level set the
-- length of the kinematic stage (at level 12 the group of X^9 Ψ^2 with the
-- fermions apart, 28820 relations, ran 20 minutes on one thread while
-- every other group was long done), so they get the row
-- reduction's threads, and the many small groups stay on one. The
-- minimum matters because a task's threads are fixed when it starts and
-- the scheduler starts a task only once its minimum is free: with a
-- minimum of one a large group starting on a busy node would run on the
-- one CPU that happened to be free. Half the maximum
-- leaves the scheduler room to share the free CPUs among the tasks it
-- starts together.
kinematicGroupMinThreads, kinematicGroupMaxThreads :: Int -> NumCPUs
kinematicGroupMaxThreads numEquations = max 1 (min 32 (numEquations `div` 1000))
kinematicGroupMinThreads numEquations = max 1 (kinematicGroupMaxThreads numEquations `div` 2)

-- | Runtime of the group task on the given threads: the relations at the
-- slowest measured rate of the level, divided by the threads as if the
-- row reduction (the C library's parallel elimination; its scaling on
-- these systems is unmeasured) sped up in proportion. Level 12: 42 ms per
-- relation for the dense X^9 Ψ^2 group (1207 s for 28820 relations on one
-- thread), 4 to 12 ms for the other large groups. The odd levels' groups
-- are sparse; 10 ms is a guess that puts the largest level-11 group
-- (9900 relations) at 100 s.
kinematicGroupRuntime :: Level -> Int -> NumCPUs -> NominalDiffTime
kinematicGroupRuntime level numEquations cpus
  | cpus <= 0 = 0
  | otherwise = fromIntegral numEquations * perRelation / fromIntegral cpus
  where
    perRelation :: NominalDiffTime
    perRelation
      | level <= 11 = 0.01
      | otherwise   = 0.045

-- | The task that joins the groups of one shard of a level: it holds the
-- groups' solutions decoded, their union and the encoding of the file.
-- The join of the largest level-12 shard (the 2.09 GB file) measured
-- 14.2 GB, seven times the file, and took 21 seconds. The estimate is
-- eight times the level's largest shard
-- file, for every shard of the level, since how large a shard is does not
-- follow from its operator count (the level-12 shards hold about 8000
-- operators each and their files range from 78 MB to 2.09 GB).
kinematicShardMemory :: Level -> MemorySize
kinematicShardMemory level = workerBaseline + fromIntegral (8 * largestKinematicShardFileBytes level)

---------- The dynamical stage ----------

-- | A chunk of dynamical equations: the kinematic solution below the top
-- two levels and the dynamical solution three levels down, whole; the
-- kinematic shards of the top two levels one at a time, of which it holds
-- the largest; the values it decodes; and the equations. Only even levels
-- have equations.
dynamicalEquationsChunkMemory :: Level -> MemorySize
dynamicalEquationsChunkMemory level =
  workerBaseline + lowerKinematicMemory (level - 2) + lowerDynamicalMemory (level - 3)
  + fileHeldMemory (largestTopKinematicShard level) + touchedValuesMemory level + equationsMemory level

-- | The equations of one chunk as formed, before the shards are read: the
-- level-12 chunks measured 1.6 to 2.1 GB at that point (410 equations
-- each), and the lower levels' chunks under 0.3 GB in all.
equationsMemory :: Level -> MemorySize
equationsMemory level
  | level <= 11 = megabytes 256
  | otherwise   = megabytes 2560

-- | The dynamical solve of a level. An odd level has no equations
-- ('BFSS.DynamicalSolution.dynamicalEquationsAtLevel') and no solve task. Levels
-- up to 8 measured under 0.2 GB. The numbers for levels 10 and 12 are
-- guesses. The solve of level 12 is the one large solve of a build at level
-- 12 or 13, and 128 GB reserve a node for it.
dynamicalSolveMemory :: Level -> MemorySize
dynamicalSolveMemory level
  | odd level   = gigabytes 1
  | level <= 8  = gigabytes 2
  | level == 10 = gigabytes 16
  | otherwise   = gigabytes 128

-- | Threads of the dynamical solve: one at odd levels, where there is
-- nothing to solve; otherwise the row reduction runs on the whole node.
dynamicalSolveThreads :: Level -> NumCPUs
dynamicalSolveThreads level
  | odd level  = 1
  | level <= 8 = 16
  | otherwise  = 128

---------- The positive matrices and the singlet vevs ----------

-- | A chunk of positive-matrix entries: the solutions below the top two
-- levels whole, one kinematic and one dynamical shard of the top levels
-- ('BFSS.Shard.shardedLevels'), the values it decodes, and the entries,
-- which it computes one at a time.
positiveMatrixChunkMemory :: Level -> MemorySize
positiveMatrixChunkMemory level =
  workerBaseline + lowerKinematicMemory (level - 2) + lowerDynamicalMemory (level - 2)
  + fileHeldMemory (largestTopKinematicShard level) + fileHeldMemory (largestTopDynamicalShard level)
  + touchedValuesMemory level + megabytes 256

-- | The zero-vev matrix of the singlet adjoint block: both solutions up
-- to the level plus the matrix. Only adjoint builds have it. The gigabyte
-- is a guess.
singletVevMatrixMemory :: Level -> MemorySize
singletVevMatrixMemory level =
  workerBaseline + lowerKinematicMemory level + lowerDynamicalMemory level + gigabytes 1

---------- The SDP writer ----------

-- | A task that holds one block of the SDP as a matrix of expressions in
-- the SDP's variables (finished block, block summary, block
-- chunks), given the block's size @n@: @n^2@
-- entries at a per-entry cost that grows with the number of variables.
-- Measured per entry: 0.04 MB at level 11 with 485 variables (0.6 GB for
-- the largest block, 123), and 0.76 MB in an SDP with 2158 variables, so
-- the cost grows about as the variables to the power 1.6 to 2. Level 12
-- should have three to four times the variables of level 11, and level 13
-- about ten times, which gives the guesses of 320 KB and 1.5 MB.
blockMemory :: Level -> Int -> MemorySize
blockMemory level n = workerBaseline + fromIntegral (n * n) * blockEntryMemory level

-- | An entry of a block, by level (see 'blockMemory').
blockEntryMemory :: Level -> MemorySize
blockEntryMemory level
  | level <= 11 = kilobytes 48
  | level == 12 = kilobytes 320
  | otherwise   = kilobytes 1536

-- | The task that writes the SDP's info. Measured 0.16 GB at level 9 and
-- 0.8 GB at level 11. Guesses above that.
polySdpInfoMemory :: Level -> MemorySize
polySdpInfoMemory level
  | level <= 9  = gigabytes 1
  | level <= 11 = gigabytes 2
  | level == 12 = gigabytes 64
  | otherwise   = gigabytes 96

---------- The reduction ----------

-- | The exact reduction of one bound, which holds the bound's program and
-- runs the solvers that suggest the steps. With 2 threads and SDPB as one
-- process it measured 0.7 GB at level 9 and 4.4 GB at level 11; it takes more
-- with more of either. Rows and operators that depend on others had been
-- removed from those programs before, and now the reduction finds them
-- itself, so it takes more than that. A guess above level 11.
reductionMemory :: Level -> MemorySize
reductionMemory level
  | level <= 9  = gigabytes 4
  | level <= 11 = gigabytes 32
  | otherwise   = gigabytes 200

reductionThreads :: NumCPUs
reductionThreads = 16
