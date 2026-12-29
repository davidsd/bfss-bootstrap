{-# LANGUAGE DuplicateRecordFields #-}
{-# LANGUAGE OverloadedStrings     #-}

-- | An example of a cluster that solves on a GPU: Caltech's Resnick cluster.
-- It builds on nodes with 64 cores and 510 GB of memory, and solves on one
-- H200 GPU.
--
-- The example for Expanse says what each definition is for. What stands in
-- angle brackets has to be replaced on this cluster as well.
module Config where

import Config.Programs   (Programs (..))
import Data.Map.Strict   qualified as Map
import Hyperion hiding (JobNodes (..))
import Hyperion.OsPath   (OsPath, (</>))
import Hyperion.OsString (OsString)
import Hyperion.Program  (Program (..), program)
import Hyperion.Slurm    (SbatchOptions (..))
import Hyperion.Slurm    qualified as Slurm

-- | Files here are removed some time after their last change.
scratchDir :: OsPath
scratchDir = "/resnick/scratch/<user>/bfss"

programs :: Programs
programs = MkPrograms
  { highs  = program (scratchDir </> "highs/bin/highs")
  , sdpb   = (program (scratchDir </> "sdpb/bin/sdpb"))
      { environmentVariables = Map.singleton "OPENBLAS_NUM_THREADS" "1" }
  , mpirun = Just (program (scratchDir </> "openmpi/bin/mpirun"))
  }

-- | More arguments of 'sdpb' for the bounds themselves: this one is built to
-- use a GPU.
solverArguments :: [OsString]
solverArguments = ["--gpu"]

-- | What a job that solves bounds asks Slurm for.
solverJob :: SbatchOptions -> SbatchOptions
solverJob options = options
  { partition      = Just "gpu"
  , constraint     = Nothing
  , nodes          = 1
  , nTasksPerNode  = 8
  , mem            = Just "32G"
  , scriptPreamble = Just "#SBATCH --gres=gpu:nvidia_h200:1"
  }

-- | How this site runs a short job, of 30 minutes at most, sooner.
testJob :: SbatchOptions -> SbatchOptions
testJob options = options { qos = Just "debug" }

config :: HyperionConfig
config = (defaultHyperionConfig (scratchDir </> "hyperion"))
  { defaultSbatchOptions = Slurm.defaultSbatchOptions { partition = Just "expansion", constraint = Just "icelake" }
  }

-- | The workers on the other nodes of a job are started with @srun@, which hands
-- on the environment. With @ssh@, the default, they do not find the shared
-- libraries that the environment of the first program names.
staticConfig :: HyperionStaticConfig
staticConfig = defaultHyperionStaticConfig { commandTransport = SRun defaultSrunCommand }

-- | The memory in bytes that the scheduler may fill on a node when Slurm does
-- not say what the job has.
memPerNode :: Int
memPerNode = 400 * 1024 * 1024 * 1024

-- | Local storage size in bytes. The nodes have about 53 GB free.
localStorageSize :: Int
localStorageSize = 45 * 1000 * 1000 * 1000

-- | Slurm gives every job a /tmp of its own on the node, and removes it with
-- the job.
localStoragePath :: Job OsPath
localStoragePath = pure "/tmp"
