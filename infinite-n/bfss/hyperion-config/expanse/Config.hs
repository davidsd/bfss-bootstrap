{-# LANGUAGE OverloadedStrings #-}

-- | An example of a cluster with Slurm: Expanse, at the San Diego
-- Supercomputer Center. It builds on nodes with 128 cores and 256 GB, and
-- solves without a GPU.
--
-- For another cluster, copy this folder and go through the definitions
-- below: each says what it is for. What stands in angle brackets has to be
-- replaced on Expanse as well.
module Config where

import Config.Programs        (Programs (..))
import Control.Monad.IO.Class (liftIO)
import Data.Map.Strict        qualified as Map
import Data.String            (fromString)
import Hyperion hiding (JobNodes (..))
import Hyperion.CommandLine   (CommandLine (..))
import Hyperion.OsPath        (OsPath, (</>))
import Hyperion.OsString      (OsString)
import Hyperion.Program       (Program (..), program)
import Hyperion.Slurm         (SbatchOptions (..))
import Hyperion.Slurm         qualified as Slurm
import System.Environment     (getEnv)

-- | The programs that a build and a solve start. Nothing is loaded
-- before one is started, so each must find its libraries by itself, or with
-- the environment variables given here.
programs :: Programs
programs = MkPrograms
  { highs  = program "/home/<user>/highs/bin/highs"
  , sdpb   = (program "/home/<user>/sdpb/bin/sdpb")
      -- This one finds all its libraries but Slurm's PMI.
      { environmentVariables = Map.singleton "LD_LIBRARY_PATH" "/cm/shared/apps/slurm/current/lib64" }
  -- With the mpirun of the Open MPI that this SDPB was built with, a reduction
  -- would run SDPB on all its cores. At level 10 a bound then took 13 to 16
  -- minutes, not 72.
  , mpirun = Nothing
  }

-- | More arguments of 'sdpb' for the bounds themselves.
solverArguments :: [OsString]
solverArguments = []

-- | What a job that solves bounds asks Slurm for: part of a node.
solverJob :: SbatchOptions -> SbatchOptions
solverJob options = options { partition = Just "shared", nodes = 1, nTasksPerNode = 8, mem = Just "16G" }

-- | How this site runs a short job, of 30 minutes at most, sooner.
testJob :: SbatchOptions -> SbatchOptions
testJob options = options { partition = Just "debug" }

-- | Where the programs keep their files (the store of finished solutions,
-- SDPs and bounds among them), and what every job asks Slurm for: the
-- partition with whole nodes, and the account that pays. At most so many jobs
-- are submitted at a time.
config :: HyperionConfig
config = (defaultHyperionConfig "/expanse/lustre/scratch/<user>/temp_project")
  { defaultSbatchOptions = Slurm.defaultSbatchOptions
      { partition = Just "compute", account = Just "<account>" }
  , maxSlurmJobs = Just 64
  }

-- | How the worker processes of a job are started on its nodes.
--
-- They run under @numactl --interleave=all@, which spreads each worker's
-- memory evenly over the eight NUMA nodes of a compute node (32 GB each).
-- Otherwise a large worker fills the NUMA nodes of the cores it runs on;
-- with no swap, the kernel then reclaims the executable's pages from those
-- NUMA nodes, and the worker spends its time reading its own code back
-- from the file system.
staticConfig :: HyperionStaticConfig
staticConfig = defaultHyperionStaticConfig
  { commandTransport = SRun $ MkCommandLine "srun" ["--nodes=1", "--ntasks=1", "--immediate", "--overlap"]
  , hostNameStrategy = GetHostEntriesExternal
  , workerWrapper    = Just $ MkCommandLine "/usr/bin/numactl" ["--interleave=all"]
  }

-- | The memory in bytes that the scheduler may fill on a node when Slurm does
-- not say what the job has. A node has 256 GB, of which Slurm lets a
-- whole-node job use 243 GiB, and the tasks' page cache and the worker
-- processes' own memory count against that limit alongside what the tasks
-- hold. So this is 208 GiB, a seventh below the limit.
memPerNode :: Int
memPerNode = 208 * 1024 * 1024 * 1024

-- | A disk that every node has for itself, where the build keeps files that
-- it needs only for a while. On Expanse a job has its own folder there, with
-- the job's number in its name, so this is asked for inside a job.
localStoragePath :: Job OsPath
localStoragePath = do
  user <- liftIO $ fromString <$> getEnv "USER"
  slurmJobId <- liftIO $ fromString <$> getEnv "SLURM_JOB_ID"
  pure $ "/scratch" </> user </> "job_" <> slurmJobId

-- | How many bytes may be used of it. Of a node's 1 TB, 933 GB are free.
localStorageSize :: Int
localStorageSize = 900 * 1000 * 1000 * 1000
