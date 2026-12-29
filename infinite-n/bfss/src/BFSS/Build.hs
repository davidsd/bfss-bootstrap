{-# LANGUAGE ScopedTypeVariables #-}
{-# LANGUAGE TypeApplications    #-}
{-# LANGUAGE ConstraintKinds #-}
{-# LANGUAGE FlexibleContexts #-}
{-# OPTIONS_GHC -fplugin=Hyperion.Static.Plugin #-}
{-# LANGUAGE ApplicativeDo         #-}
{-# LANGUAGE DataKinds             #-}
{-# LANGUAGE DeriveAnyClass        #-}
{-# LANGUAGE DerivingStrategies    #-}
{-# LANGUAGE DuplicateRecordFields #-}
{-# LANGUAGE LambdaCase            #-}
{-# LANGUAGE NoFieldSelectors      #-}
{-# LANGUAGE OverloadedRecordDot   #-}
{-# LANGUAGE OverloadedStrings     #-}
{-# LANGUAGE StaticPointers        #-}
{-# LANGUAGE TypeFamilies          #-}

-- | Building polynomial SDPs: one scheduler run per build, whatever the
-- level. This module is the top of the build graph: it holds the entry point
-- 'buildPolySdp' and the driver that roots a build's task map. The graph
-- itself is the tasks of the kinematic and dynamical solutions and the
-- positive matrices, and "BFSS.Build.PolySdpWriter", which writes the SDP;
-- "BFSS.Build.Config" is what they share.
--
-- Nothing under "BFSS.Build" knows which resolver a build uses:
-- 'buildPolySdp' works for any resolver satisfying 'PolySdpResolver', and the
-- programs choose one ("BFSS.Programs").
--
-- Every task reads only files it has declared as inputs and writes only files
-- it has declared as outputs, so the scheduler knows where everything lives
-- and can move files between nodes and clean them up; the storage of each
-- key is a free choice. The reduction is an exception: it declares only its
-- outcome, and writes the other files of the bound next to it. A build that
-- dies part way is restarted and picks up from the files it finds
-- ('polySdpTaskMap').
module BFSS.Build
  ( PolySdpBuildConfig (..)
  , PolySdpResolver
  , polySdpTaskMap
  , LocalStorage (..)
  , buildPolySdp
  , BoundResolver
  , buildBounds
  ) where

import BFSS.Build.Config          (PolySdpBuildConfig (..), PolySdpBuildConfigs,
                                   polySdpBuildConfigs)
import BFSS.Build.DynamicalSolution (DynamicalSolutionNumChunks)
import BFSS.Build.KinematicSolution (KinematicRelationsChunkSize)
import BFSS.Build.PolySdpWriter   (PolySdpAssemblyKey (..))
import BFSS.Build.Reduction       (BoundFileKey, BoundKey (..), ReductionSolvers,
                                   checkBound, forgetUnfinished)
import BFSS.Build.SingletVev      (SingletVevNumThreads)
import BFSS.Build.Stats           (StatsDir (..))
import BFSS.PolySdp               (PolySdpKey)
import Config qualified
import Control.Exception          (throwIO)
import Control.Monad.IO.Class     (liftIO)
import Data.Foldable              (for_)
import System.Environment         (lookupEnv)
import Text.Read                  (readMaybe)
import Data.Binary                (Binary)
import Data.Map.Strict            qualified as Map
import Data.Set                   qualified as Set
import Hyperion                   (Job)
import Hyperion.Util.ToPath      (hashBasePath)
import Hyperion.Log               qualified as Log
import Hyperion.OsPath            (OsPath, (<.>), (</>))
import Hyperion.Scheduler         (FileSize (..), HasTaskChain, MemorySize (..),
                                   PathResolver (..), TaskFilesT, TaskMap,
                                   WrappedTask,
                                   encodeJsonFileAtomic, mkTaskMap,
                                   mkEstimatedTaskMap,
                                   recordToStats, runTaskFiles, runTasks,
                                   writeTaskStats)
import Hyperion.Scheduler.Config qualified
import Hyperion.Scheduler.Task.HasConfig (Configs (..))
import Data.List.Extra            (nubOrd)

---------- The task map of a build ----------

-- | The constraints on a resolver for building a polynomial SDP: the task
-- chain of the key a build is rooted at. Any resolver satisfying them will
-- do; the programs choose one.
type PolySdpResolver r = HasTaskChain (TaskFilesT IO) r PolySdpBuildConfigs PolySdpAssemblyKey

-- | The task map that builds one polynomial SDP, chunks and assembly
-- included, rooted at the assembly. A finished SDP gives a map with the
-- assembly root alone, which has nothing to run. 'mkTaskMap' prunes every key
-- whose outputs exist.
polySdpTaskMap :: PolySdpResolver r => r -> PolySdpBuildConfig -> PolySdpKey -> TaskFilesT IO (TaskMap WrappedTask)
polySdpTaskMap resolver cfg key =
  mkTaskMap resolver (polySdpBuildConfigs cfg) MkPolySdpAssemblyKey { polySdpKey = key }

---------- The build ----------

-- | A disk that every node has for itself. The scheduler copies a file there
-- from node to node, and removes it when no task needs it any more.
data LocalStorage = MkLocalStorage
  { path :: OsPath
  , size :: FileSize
  }

schedulerConfig :: MemorySize -> Maybe LocalStorage -> Hyperion.Scheduler.Config.Config
schedulerConfig nodeMemory localStorage =
  Hyperion.Scheduler.Config.MkConfig
    { nodeMemory           = nodeMemory
    , nodeLocalStorageSize = maybe (FileSize 0) (.size) localStorage
    , localStoragePath     = maybe mempty (.path) localStorage
    , reportInterval       = 60 -- seconds between progress reports
    }

-- | The memory the scheduler may fill on a node: what SLURM gave the job
-- per node (@SLURM_MEM_PER_NODE@, in megabytes), less a sixteenth for the
-- system and the worker, when the master runs inside the job; or the
-- configuration's constant for a compute node when it does not, or when the
-- job has the whole node.
jobNodeMemory :: IO MemorySize
jobNodeMemory = lookupEnv "SLURM_MEM_PER_NODE" >>= \case
  Nothing   -> pure (MemorySize Config.memPerNode)
  Just text -> case readMaybe text of
    Just megabytes | megabytes > 0 -> pure (MemorySize (megabytes * 1024 * 1024 * 15 `div` 16))
    -- A job may ask for all memory of a node by asking for 0.
    Just 0 -> pure (MemorySize Config.memPerNode)
    _      -> ioError (userError ("SLURM_MEM_PER_NODE is not a number of megabytes: " <> show text))

-- | Build the given polynomial SDPs in one scheduler run, with any resolver
-- that satisfies 'PolySdpResolver' (the programs choose one; see
-- "BFSS.Programs.BoundJobs").
-- The task map is the union of the maps of the keys, so chunk tasks shared
-- between SDPs (the same level and scan operators) run once.
-- A restarted build resumes where it stopped.
buildPolySdp
  :: (PolySdpResolver r, PathResolver r StatsDir)
  => PolySdpBuildConfig
  -> Maybe LocalStorage
  -> Job r
  -> [PolySdpKey]
  -> Job ()
buildPolySdp cfg localStorage getResolver keys = do
  resolver <- getResolver
  runBuild localStorage resolver keys $
    Map.unionsWith Set.union <$> traverse (polySdpTaskMap resolver cfg) keys

-- | The configurations of every kind of task of a build of bounds.
type BoundConfigs =
  Configs '[ReductionSolvers, KinematicRelationsChunkSize, DynamicalSolutionNumChunks, SingletVevNumThreads, PolySdpBuildConfig]

-- | The constraints on a resolver for building bounds.
type BoundResolver r =
  ( PolySdpResolver r
  , HasTaskChain (TaskFilesT IO) r BoundConfigs BoundKey )

-- | Build the given bounds in one scheduler run: the polynomial SDPs that
-- they need, each once and complete, and the exact reduction of every bound
-- ("BFSS.Build.Reduction"). Finished SDPs and bounds are not built again. A
-- bound whose reduction an earlier build could not finish is tried again.
buildBounds
  :: (BoundResolver r, PathResolver r BoundFileKey, PathResolver r StatsDir)
  => PolySdpBuildConfig
  -> ReductionSolvers
  -> Maybe LocalStorage
  -> Job r
  -> [BoundKey]
  -> Job ()
buildBounds cfg solvers localStorage getResolver bounds = do
  for_ bounds $ \bound -> either (liftIO . throwIO) pure (checkBound bound)
  resolver <- getResolver
  liftIO $ for_ bounds (forgetUnfinished (resolvePath resolver))
  runBuild localStorage resolver bounds $ do
    polySdps <- traverse (polySdpTaskMap resolver cfg) (nubOrd (map (.polySdpKey) bounds))
    reductions <- traverse (mkTaskMap resolver (CCons solvers (polySdpBuildConfigs cfg))) bounds
    pure (Map.unionsWith Set.union (polySdps <> reductions))

-- | Make a task map and run it with the scheduler, and write the task
-- records and statistics of the run to the stats directory, in files named
-- after the given label: the keys the run was for.
runBuild
  :: (Binary label, PathResolver r StatsDir)
  => Maybe LocalStorage
  -> r
  -> label
  -> TaskFilesT IO (TaskMap WrappedTask)
  -> Job ()
runBuild localStorage resolver label mkMap = do
  nodeMemory <- liftIO jobNodeMemory
  let config = schedulerConfig nodeMemory localStorage
  taskMap <- liftIO $ runTaskFiles config $ mkMap >>= mkEstimatedTaskMap mempty
  let
    statsDir = resolvePath resolver MkStatsDir
    taskRecordsFile  = statsDir </> hashBasePath "task_records"   label <.> "json"
    newTaskStatsFile = statsDir </> hashBasePath "task_stats_new" label <.> "json"
  newTaskRecords <- runTasks config taskMap
  Log.info "Writing task records to file" taskRecordsFile
  encodeJsonFileAtomic taskRecordsFile newTaskRecords
  writeTaskStats newTaskStatsFile (foldMap recordToStats newTaskRecords)
