{-# OPTIONS_GHC -fplugin=Hyperion.Static.Plugin #-}
{-# LANGUAGE ApplicativeDo         #-}
{-# LANGUAGE DataKinds             #-}
{-# LANGUAGE DeriveAnyClass        #-}
{-# LANGUAGE DerivingStrategies    #-}
{-# LANGUAGE DerivingVia           #-}
{-# LANGUAGE DuplicateRecordFields #-}
{-# LANGUAGE NoFieldSelectors      #-}
{-# LANGUAGE OverloadedRecordDot   #-}
{-# LANGUAGE OverloadedStrings     #-}
{-# LANGUAGE ScopedTypeVariables   #-}
{-# LANGUAGE StandaloneDeriving    #-}
{-# LANGUAGE StaticPointers        #-}
{-# LANGUAGE TypeApplications      #-}
{-# LANGUAGE TypeFamilies          #-}
{-# LANGUAGE UndecidableInstances  #-}

-- | The dynamical stage of a build: the tasks that compute the dynamical
-- solution ("BFSS.DynamicalSolution") level by level. Two kinds of task,
-- neither of which adds tasks.
--
-- * An equation chunk ('DynamicalEquationsChunkKey') computes a slice of the
--   level's equations written in the free correlators and writes them. It
--   reads the lower levels of the kinematic solution and the dynamical
--   solution three levels down whole, and the kinematic shards of the top
--   two levels one at a time: an equation's terms sit on strings one letter
--   apart, so a chunk touches many shards, and it holds one at a time
--   rather than the whole top level ('BFSS.Shard.shardedLevels').
--
-- * The solve ('DynamicalSolutionKey'), one per level with equations (the even
--   levels, see 'BFSS.DynamicalSolution.dynamicalEquationsAtLevel'), reads the
--   level's chunks and row-reduces them in one piece: the equations couple
--   the orbits, so the solve cannot be split. Its outputs are the shards
--   ('DynamicalShardKey', one file per shard of the level, "BFSS.Shard"): the
--   pivots of the level dealt out by the orbit of their trace. There is no
--   file holding a whole level, and a level's files hold only that level's
--   pivots, not those of the levels below.
module BFSS.Build.DynamicalSolution
  ( DynamicalEquationsChunkKey (..)
  , DynamicalSolutionKey (..)
  , DynamicalShardKey (..)
  , DynamicalShardSolution (..)
  , DynamicalSolutionNumChunks
  , dynamicalSolveLevels
  , dynamicalShardKeys
  , dynamicalShardKeysUpTo
  , fetchDynamicalSolutionUpTo
  , lowerLevelDynamicalKeys
  , dynamicalShardKeyOf
  , readDynamicalShards
  , readSolutions
  ) where

import BFSS.Build.Estimates         (BuildTask (..), dynamicalSolveThreads)
import BFSS.Build.KeyPath           (KeyPath (..), keyPaths,
                                     readValueAt, saveToOutKey)
import BFSS.Build.KinematicSolution (KinematicShardKey (..),
                                     lowerLevelKinematicKeys,
                                     readKinematicShard, readKinematicShards,
                                     topLevelKinematicKeys)
import BFSS.ToRelativePath          (ToRelativePath (..))
import BFSS.DynamicalSolution       (DynamicalEquation (..), DynamicalSolution (..),
                                     dynamicalColumnOrder, dynamicalEquationsAtLevel,
                                     dynamicalEquationUnNormalized, dynamicalPivotTr,
                                     isDynamicalPivot, reduceWithSolutions,
                                     shardOfPivot)
import BFSS.KinematicSolution       (KinematicSolution)
import BFSS.Level                   (Level, levelSlug)
import BFSS.Shard                   (Shard (..), shardSlug, shardedLevels, shardsAtLevel,
                                     termsByTopShard)
import BFSS.Tr                      (MultiTr, Tr, TracePolynomial, scanOpsSlug)
import BFSS.Util                    (foldMapM)
import Bootstrap.Build              (Fetches (..))
import Bootstrap.Math.FreeVect      (FreeVect)
import Bootstrap.Math.FreeVect      qualified as FreeVect
import Bootstrap.Math.MonoidRing    (MonoidRing (..))
import Control.Exception            (evaluate)
import Control.Monad                (foldM, forM_)
import Data.Foldable                (for_)
import Control.Monad.IO.Class       (liftIO)
import Data.Aeson                   (ToJSON)
import Data.Binary                  (Binary)
import Data.List                    (sortOn)
import Data.List.Extra              (chunksOf)
import Data.Map.Strict              qualified as Map
import Data.Maybe                   (catMaybes)
import Data.Set                     (Set)
import Data.Set                     qualified as Set
import Data.Store                   (Store)
import GHC.Generics                 (Generic)
import Hyperion                     (Process, Static (..))
import Hyperion.Util.ToPath        (dirScatteredHashBasePath)
import Hyperion.Log                 qualified as Log
import Hyperion.OsPath              (takeDirectory, (<.>), (</>))
import Hyperion.OsString            qualified as OsString
import Hyperion.Scheduler           (DepKeys, FetchesKey,
                                     FetchesPath,
                                     HasTaskChain (..), NumCPUs,
                                     TaskChain (..),
                                     TaskKey (..), TaskKind (..),
                                     ToFileStatKey (..), ReadValue (..), SaveValue (..), ValueType,
                                     contramapKey)
import Hyperion.Util                (randomOsString)
import LazilyDecodedMap             (LazilyDecodedMap (..),
                                     hPutLazilyDecodedMap)
import Math.SparseReduce            (sparseReduceRows)
import SparseRREF.SparseMatrix      (RrefOptions (..), Threads (..),
                                     defaultRrefOptions)
import System.Directory.OsPath      (createDirectoryIfMissing, renameFile)
import System.IO                    (Handle, IOMode (WriteMode), withBinaryFile)

---------- Keys and Objects ----------

data DynamicalEquationsChunkKey = MkDynamicalEquationsChunkKey
  { equations :: [DynamicalEquation]
  , level     :: Level
  , scanOps   :: [Tr]
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON, Static Binary, Static TaskKey, ToFileStatKey, ReadValue, SaveValue)

type instance ValueType DynamicalEquationsChunkKey = [FreeVect MultiTr Rational]

-- | The solve of one level: the task, whose outputs are the level's
-- 'DynamicalShardKey's and which has no file of its own.
data DynamicalSolutionKey = MkDynamicalSolutionKey
  { level   :: Level
  , scanOps :: [Tr]
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON, Static Binary, Static TaskKey, ToFileStatKey)

-- | One shard of a level's dynamical solution: the pivots of the level's
-- solve whose trace lies in the shard ('BFSS.Shard.Shard', which carries
-- the level). Written by the level's 'DynamicalSolutionKey'; in the task chain
-- it stands for that task.
data DynamicalShardKey = MkDynamicalShardKey
  { shard   :: Shard
  , scanOps :: [Tr]
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON, Static Binary, ReadValue, SaveValue, ToFileStatKey)

-- | The part of a level's dynamical solution that one shard holds: pivots
-- of that level only.
newtype DynamicalShardSolution = MkDynamicalShardSolution { solution :: DynamicalSolution }
  deriving newtype (Eq, Ord, Show, Binary, Semigroup, Monoid)

-- | Stored value by value, so that a reader decodes only the pivots it
-- looks up ("LazilyDecodedMap").
deriving via (LazilyDecodedMap Tr TracePolynomial) instance Store DynamicalShardSolution

type instance ValueType DynamicalShardKey = DynamicalShardSolution

instance ToRelativePath DynamicalShardKey where
  toRelativePath key =
    "dynamical_shards"
    </> scanOpsSlug key.scanOps
    </> levelSlug key.shard.level
    </> shardSlug key.shard
    <.> "bin"

-- | In the task chain a 'DynamicalShardKey' is the task that writes it, the
-- solve of its level: a reader that depends on a shard depends on that
-- solve, and the solve is made once however many of its shards are asked
-- for (the pattern of 'BFSS.Build.PolySdpWriter.PolySdpChunkKey').
instance {-# OVERLAPPING #-} HasTaskChain m r c DynamicalSolutionKey => HasTaskChain m r c DynamicalShardKey where
  taskChain resolver cfg = case taskChain @m @r @c @DynamicalSolutionKey resolver cfg of
    TaskNode link rest -> TaskNode (contramapKey solveKeyOf link) rest

solveKeyOf :: DynamicalShardKey -> DynamicalSolutionKey
solveKeyOf key = MkDynamicalSolutionKey { level = key.shard.level, scanOps = key.scanOps }

-- | The levels up to the given one that have equations, and so a solve and
-- shards: the even levels ('BFSS.DynamicalSolution.dynamicalEquationsAtLevel'; the
-- level-2 solve has equations that determine nothing and writes an empty
-- shard).
dynamicalSolveLevels :: Level -> [Level]
dynamicalSolveLevels upTo = [2, 4 .. upTo]

-- | The shards of a level's solve, in order; none for a level without one.
dynamicalShardKeys :: Level -> [Tr] -> [DynamicalShardKey]
dynamicalShardKeys level scanOps
  | level `elem` dynamicalSolveLevels level =
      [ MkDynamicalShardKey { shard = shard, scanOps = scanOps } | (shard, _) <- shardsAtLevel level ]
  | otherwise = []

-- | The shards of every solve up to a level: the whole dynamical solution
-- a build of that level uses, in pieces.
dynamicalShardKeysUpTo :: Level -> [Tr] -> [DynamicalShardKey]
dynamicalShardKeysUpTo level scanOps = [ key | l <- dynamicalSolveLevels level, key <- dynamicalShardKeys l scanOps ]

-- | The whole dynamical solution up to a level, every shard read and joined.
--
-- AVOID at the top levels of a build. Joining every shard rebuilds in
-- memory the whole solution that the shards exist to spare (30 GB for
-- level 12 by the estimates) and makes every shard a dependency of the
-- caller. Its proper uses are the lower levels a task needs whole, which
-- are small (below the top level they are a five-hundredth of the bytes at
-- level 11), the tests, and the command-line tools.
fetchDynamicalSolutionUpTo
  :: (Applicative m, FetchesKey DynamicalShardKey m)
  => Level
  -> [Tr]
  -> m DynamicalSolution
fetchDynamicalSolutionUpTo level scanOps = foldMapM fetchShard (dynamicalShardKeysUpTo level scanOps)
  where
    fetchShard key = do
      shard :: DynamicalShardSolution <- fetch key
      pure shard.solution

---------- The dynamical side of reading by shard ----------

-- | The dynamical shards a task at a build level reads whole: every shard
-- of every solve below the sharded levels ('BFSS.Shard.shardedLevels').
lowerLevelDynamicalKeys :: Level -> [Tr] -> [DynamicalShardKey]
lowerLevelDynamicalKeys level scanOps =
  dynamicalShardKeysUpTo (minimum (shardedLevels level) - 1) scanOps

-- | The dynamical shard file of a shard: none when the shard's level has no
-- solve.
dynamicalShardKeyOf :: [Tr] -> Shard -> Maybe DynamicalShardKey
dynamicalShardKeyOf scanOps shard
  | shard.level `elem` dynamicalSolveLevels shard.level =
      Just MkDynamicalShardKey { shard = shard, scanOps = scanOps }
  | otherwise = Nothing

-- | Reads one dynamical shard file.
readDynamicalShard :: KeyPath DynamicalShardKey -> IO DynamicalSolution
readDynamicalShard file = do
  shard <- readValueAt file
  pure shard.solution

-- | Reads and joins dynamical shard files. The join is built here rather
-- than at its first use, so that its time and memory fall to the reading
-- step and the shards' own maps can be collected.
readDynamicalShards :: [KeyPath DynamicalShardKey] -> IO DynamicalSolution
readDynamicalShards files = foldMapM readDynamicalShard files >>= evaluate

-- | Reads and joins the given shard files of both solutions.
readSolutions :: [KeyPath KinematicShardKey] -> [KeyPath DynamicalShardKey] -> IO (KinematicSolution, DynamicalSolution)
readSolutions kinematicFiles dynamicalFiles = do
  kinematic <- readKinematicShards kinematicFiles
  dynamical <- readDynamicalShards dynamicalFiles
  pure (kinematic, dynamical)

---------- The equation chunks ----------

type instance DepKeys DynamicalEquationsChunkKey = '[KinematicShardKey, DynamicalShardKey]

-- | Writes the chunk file ('saveToOutKey'); its inputs are the shard files
-- ('keyPaths'): the lower levels, the dynamical solution three levels
-- down, and every kinematic shard of the top two levels, since which of
-- them the equations touch is only known once the equations are formed.
-- The process reads the lower levels once, then the terms of each
-- equation sorted by shard: the shard-less terms first, then shard by
-- shard, reading the shard, rewriting its terms of every equation, adding
-- them in and letting the shard go before the next.
dynamicalEquationsChunkTask
  :: (Applicative f, FetchesPath DynamicalEquationsChunkKey f, FetchesPath KinematicShardKey f, FetchesPath DynamicalShardKey f)
  => NumCPUs -> DynamicalSolutionNumChunks -> DynamicalEquationsChunkKey -> f (Process ())
dynamicalEquationsChunkTask _ _ key = do
  lowerLevelKinematicFiles <- keyPaths (lowerLevelKinematicKeys level)
  topShardKinematicFiles <- keyPaths (topLevelKinematicKeys level)
  dynamicalFiles <- keyPaths (dynamicalShardKeysUpTo (key.level - 3) key.scanOps)
  saveChunk <- saveToOutKey key
  pure $ saveChunk $ do
    (lowerLevelKinematic, dynamical) <- liftIO $ readSolutions lowerLevelKinematicFiles dynamicalFiles
    let
      -- Each equation's terms, sorted by the shard of the trace they need
      -- (Nothing: a level read whole).
      equationTermsByShard = [ termsByTopShard level (dynamicalEquationUnNormalized equation) | equation <- key.equations ]
      shardsTouched = Set.toList (Set.unions [ Set.fromList (catMaybes (Map.keys terms)) | terms <- equationTermsByShard ])
      -- Every equation's terms of the given shard, rewritten with the given
      -- kinematic solution and the dynamical solution.
      rewriteTermsOfShard shard kinematic =
        [ getMonoidRing (reduceWithSolutions kinematic dynamical (Map.findWithDefault 0 shard terms))
        | terms <- equationTermsByShard ]
      -- Read one shard, rewrite its terms of every equation, add them in.
      addShard equationsSoFar shard = liftIO $ do
        shardSolution <- readKinematicShard (topShardKinematicFiles Map.! shard)
        forceFreeVects (zipWith (+) equationsSoFar (rewriteTermsOfShard (Just shard) (lowerLevelKinematic <> shardSolution)))
    shardlessParts <- liftIO $ forceFreeVects (rewriteTermsOfShard Nothing lowerLevelKinematic)
    equations <- foldM addShard shardlessParts shardsTouched
    Log.info "Dynamical-equation chunk (level, equations, shards touched)" (key.level, length key.equations, length shardsTouched)
    pure equations
  where
    level = key.level

-- | Evaluates a list of combinations, keys and coefficients, so that what
-- they were computed from can be let go (a task that rewrites with one
-- shard of a solution at a time uses it between shards).
forceFreeVects :: [FreeVect b k] -> IO [FreeVect b k]
forceFreeVects combinations = do
  _ <- evaluate (sum [ length (FreeVect.toList combination) | combination <- combinations ])
  pure combinations

-- | Computes a slice of the level's equations in the free correlators;
-- adds no tasks.
instance TaskKey DynamicalEquationsChunkKey where
  type TaskConfig DynamicalEquationsChunkKey = DynamicalSolutionNumChunks
  type StatKeyOf DynamicalEquationsChunkKey = BuildTask
  taskKind = CustomTask dynamicalEquationsChunkTask
  toStatKey _ key = Just (DynamicalEquationsChunk key.level)
  tag _ = Just "DynamicalEquationsChunk"

instance ToRelativePath DynamicalEquationsChunkKey where
  toRelativePath key =
    "dynamical_equations_chunks"
    </> dirScatteredHashBasePath "dynamical_equations_chunk" key
    <.> "bin"

---------- The solve ----------

type instance DepKeys DynamicalSolutionKey = '[DynamicalEquationsChunkKey]

newtype DynamicalSolutionNumChunks = MkDynamicalSolutionNumChunks Int
  deriving newtype (Eq, Ord, Show, Binary, ToJSON, Num, Static Binary)

-- | Writes the shard files, its outputs, and reads the chunk files, its
-- inputs (both through 'keyPaths'; the scheduler derives the graph from
-- them). The chunks are already written in the free correlators, so the
-- solve needs no solution of a lower level.
--
-- The equations of a large level do not fit in memory as Haskell values
-- (at level 12 they are 26 GB in 512 files,
-- 750 million terms), so the process never holds them all. It reads the
-- chunk files once to collect every term, then again to feed each
-- equation into the row reduction as it is read, and after the reduction
-- it writes each shard file entry by entry, reading one pivot's row at a
-- time from the reduced matrix, which stays in the library.
dynamicalSolutionTask
  :: (Applicative f, FetchesPath DynamicalShardKey f, FetchesPath DynamicalEquationsChunkKey f)
  => NumCPUs -> DynamicalSolutionNumChunks -> DynamicalSolutionKey -> f (Process ())
dynamicalSolutionTask numThreads numChunks key = do
  outputFiles <- keyPaths (dynamicalShardKeys key.level key.scanOps)
  chunkFiles <- keyPaths (chunkKeysOf numChunks key.level key.scanOps)
  pure $ do
    terms <- liftIO (termsOfChunks chunkFiles)
    Log.info "Dynamical solve, the terms collected (level, equations, terms)" (key.level, numEquations, Set.size terms)
    pivotCount <- liftIO $
      sparseReduceRows (rrefOptionsOn numThreads) dynamicalColumnOrder (isDynamicalPivot key.scanOps) terms numEquations (deliverEquations chunkFiles) $ \solved -> do
        let
          -- Each shard's pivots, each with the action that reads its value.
          pivotsByShard = Map.fromListWith (++)
            [ (shardOfPivot key.level tr, [(tr, readPivotValue)])
            | (pivot, readPivotValue) <- solved
            , let tr = dynamicalPivotTr pivot ]
        for_ outputFiles $ \file -> do
          let pivots = sortOn fst (Map.findWithDefault [] file.key.shard pivotsByShard)
          writeShardFile file [ (tr, MkMonoidRing <$> readPivotValue) | (tr, readPivotValue) <- pivots ]
        pure (length solved)
    Log.info "Dynamical solve (level, equations, pivots, shards)" (key.level, numEquations, pivotCount, length outputFiles)
  where
    numEquations = equationCount key.level

-- | The chunk keys of a level's equations. The equations are dealt into
-- chunks as consecutive runs of the list, not round robin: equations next
-- to each other in the list have their terms on nearby strings, so a run
-- touches a few shards and a few thousand pivots, where a round-robin
-- chunk touches every shard and a sixth of the level's pivots (at level 12,
-- 2 to 36 MB of values against 1.7 GB). The solution does not
-- depend on the order of the equations.
chunkKeysOf :: DynamicalSolutionNumChunks -> Level -> [Tr] -> [DynamicalEquationsChunkKey]
chunkKeysOf (MkDynamicalSolutionNumChunks numChunks) level scanOps =
  [ MkDynamicalEquationsChunkKey equations level scanOps
  | equations <- chunksOf runLength equationsOfLevel ]
  where
    equationsOfLevel = dynamicalEquationsAtLevel (fromIntegral level)
    runLength = max 1 ((length equationsOfLevel + numChunks - 1) `div` numChunks)

-- | The number of equations of a level.
equationCount :: Level -> Int
equationCount level = length (dynamicalEquationsAtLevel (fromIntegral level))

-- | The row reduction's options for a task on the given threads.
rrefOptionsOn :: NumCPUs -> RrefOptions
rrefOptionsOn numThreads = defaultRrefOptions { threads = NumThreads numThreads, verbose = True, printStep = 100 }

-- | Every term of the equations in the chunk files, the files read one at
-- a time; the union is forced after each so that the chunk can be let go.
termsOfChunks :: [KeyPath DynamicalEquationsChunkKey] -> IO (Set MultiTr)
termsOfChunks = foldM addTermsOfChunk Set.empty
  where
    addTermsOfChunk terms file = do
      equations <- readValueAt file
      evaluate (Set.union terms (Set.unions [ Map.keysSet (FreeVect.toMap equation) | equation <- equations ]))

-- | Reads the chunk files in order and feeds every equation to the action
-- as it comes.
deliverEquations :: [KeyPath DynamicalEquationsChunkKey] -> (FreeVect MultiTr Rational -> IO ()) -> IO ()
deliverEquations files insert =
  forM_ files $ \file -> do
    equations <- readValueAt file
    mapM_ insert equations

-- | Writes a shard's pivots as the shard file, entry by entry: the form
-- 'saveValue' writes for a 'DynamicalShardSolution', without the map in memory
-- ('hPutLazilyDecodedMap').
writeShardFile :: KeyPath DynamicalShardKey -> [(Tr, IO TracePolynomial)] -> IO ()
writeShardFile file pivots =
  withOutputFile file $ \handle -> hPutLazilyDecodedMap handle pivots

-- | Runs a writer on a task's output file, written under a temporary name
-- and renamed once complete, as the scheduler's own writer does.
withOutputFile :: KeyPath k -> (Handle -> IO ()) -> IO ()
withOutputFile file write = do
  salt <- randomOsString 6
  let temporary = file.path <> "_" <> salt
  createDirectoryIfMissing True (takeDirectory file.path)
  withBinaryFile (OsString.toString temporary) WriteMode write
  renameFile temporary file.path

-- | Row-reduces the level's equations in one piece and writes one file per
-- shard; adds no tasks. Only levels in 'dynamicalSolveLevels' have this task.
instance TaskKey DynamicalSolutionKey where
  type TaskConfig DynamicalSolutionKey = DynamicalSolutionNumChunks
  type OutKey DynamicalSolutionKey = DynamicalShardKey
  type StatKeyOf DynamicalSolutionKey = BuildTask
  taskKind = CustomTask dynamicalSolutionTask
  toStatKey _ key = Just (DynamicalSolution key.level)
  maxThreads _ _ key = dynamicalSolveThreads key.level
  tag _ = Just "DynamicalSolution"
