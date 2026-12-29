{-# LANGUAGE DuplicateRecordFields #-}
{-# LANGUAGE OverloadedRecordDot   #-}
{-# LANGUAGE OverloadedStrings     #-}

-- | What all programs share: the solvers of the site, the folder that keeps the
-- results of all runs, and which files go where.
module BFSS.Programs.Defaults
  ( siteReductionSolvers
  , siteSolver
  , reductionPrograms
  , defaultStorageStrategy
  , getLocalStorage
  , mkPathResolver
  , persistentDir
  ) where

import BFSS.Bound.Solve                  (Solver (..))
import BFSS.Build                        (LocalStorage (..))
import BFSS.Build.Reduction              (ReductionSolvers (..))
import BFSS.Programs.DefaultPathResolver (DefaultPathResolver,
                                          PathResolverWithStrategy (..),
                                          StorageStrategy (..),
                                          StorageType (..))
import Config qualified
import Config.Programs                   (Programs (..))
import Data.Map.Strict                   (Map)
import Data.Map.Strict                   qualified as Map
import Data.Text                         (Text)
import Hyperion                          (HyperionConfig (..), Job)
import Hyperion.OsPath                   (OsPath, dropDrive, (</>))
import Hyperion.OsString                 (fromString)
import Hyperion.Program                  (Program)
import Hyperion.Scheduler                (FileSize (..))

-- | The solvers of the reduction stage: the programs of the site.
siteReductionSolvers :: ReductionSolvers
siteReductionSolvers = MkReductionSolvers
  { highs  = Config.programs.highs
  , sdpb   = Config.programs.sdpb
  , mpirun = Config.programs.mpirun
  }

-- | SDPB as the site solves the bounds themselves.
siteSolver :: Solver
siteSolver = MkSolver { program = siteReductionSolvers.sdpb, arguments = Config.solverArguments }

-- | These programs by name, for the check that they are there before a job
-- is submitted.
reductionPrograms :: Map Text Program
reductionPrograms = Map.fromList $
  [ ("highs", siteReductionSolvers.highs)
  , ("sdpb",  siteReductionSolvers.sdpb)
  ] <> [ ("mpirun", mpirun) | Just mpirun <- [siteReductionSolvers.mpirun] ]

-- | The store that all runs share: the kinematic and dynamical solutions,
-- the SDPs, and the reduced bounds with their solutions. What is there is
-- not made again.
persistentDir :: OsPath
persistentDir = Config.config.dataDir </> fromString ("bfss-store-" <> show storeVersion)

-- | Nothing in the store says which code made it. Raise this number with
-- every change of the code that changes a result or the format of a file:
-- everything is then made again, in a new store.
storeVersion :: Int
storeVersion = 3

-- | Where the files of each kind go: 'Local' is the node's own disk, 'Global'
-- the run's work directory, 'Persistent' the store.
defaultStorageStrategy :: StorageStrategy
defaultStorageStrategy = MkStorageStrategy
  -- The kinematic stage (BFSS.Build.KinematicSolution): the relation chunks
  -- and the solved groups are intermediates of one run; the shards of the
  -- level's solution are the product, kept in the store.
  { kinematicRelationsChunkStorage = Local
  , kinematicGroupStorage          = Local
  , kinematicShardStorage          = Persistent
  , dynamicalEquationsChunkStorage = Local
  , dynamicalShardStorage          = Persistent
  , positiveMatrixChunkStorage     = Global
  , finishedBlockStorage           = Global
  , blockSummaryStorage            = Global
  , singletOpsZeroVevMatrixStorage = Global
  -- The SDP directory: info.bin, info.json and the chunk files
  -- (BFSS.Build.PolySdpWriter). The product of a build.
  , polySdpStorage                 = Persistent
  -- The reduced bounds, their certificates and the programs they come from.
  , boundStorage                   = Persistent
  , statsStorage                   = Global
  }

-- | The disk that every node of the site has for itself. Asked for inside a
-- job, since its path may have the job's number.
getLocalStorage :: Job LocalStorage
getLocalStorage = do
  path <- Config.localStoragePath
  pure MkLocalStorage { path = path, size = FileSize Config.localStorageSize }

-- | Build a resolver with a caller-supplied storage strategy, so a program can
-- deviate from 'defaultStorageStrategy' without changing it for everything else.
mkPathResolver :: StorageStrategy -> OsPath -> Job DefaultPathResolver
mkPathResolver strategy workDir = do
  localStorage <- getLocalStorage
  pure $ MkPathResolverWithStrategy
    { globalDir     = workDir
    , localDir      = localStorage.path </> dropDrive workDir
    , persistentDir = persistentDir
    , storageStrategy = strategy
    }
