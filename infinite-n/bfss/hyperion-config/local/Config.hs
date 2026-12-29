{-# LANGUAGE OverloadedStrings #-}

-- | One's own computer, the default. It is enough for bfss-util, which builds,
-- reduces and solves on the machine where it runs. The programs of bfss-exe
-- submit Slurm jobs, so they need the settings of a cluster: for examples
-- see the folders @expanse@ and @caltech@ next to this one.
module Config where

import Config.Programs   (Programs (..))
import Hyperion hiding (JobNodes (..))
import Hyperion.OsPath   (OsPath)
import Hyperion.OsString (OsString)
import Hyperion.Program  (program)
import Hyperion.Slurm    (SbatchOptions)

-- | Found in the folders of the @PATH@.
programs :: Programs
programs = MkPrograms
  { highs  = program "highs"
  , sdpb   = program "sdpb"
  , mpirun = Nothing
  }

-- | More arguments of 'sdpb' for the bounds themselves.
solverArguments :: [OsString]
solverArguments = []

-- | What a job that solves bounds asks Slurm for.
solverJob :: SbatchOptions -> SbatchOptions
solverJob = id

-- | How this site runs a short job, of 30 minutes at most, sooner.
testJob :: SbatchOptions -> SbatchOptions
testJob = id

config :: HyperionConfig
config = defaultHyperionConfig "hyperion"

staticConfig :: HyperionStaticConfig
staticConfig = defaultHyperionStaticConfig

-- | How much memory, in bytes, the tasks that run at the same time may
-- take. A task that is expected to need more than this runs alone. In a
-- Slurm job the memory of the job counts instead.
memPerNode :: Int
memPerNode = 8 * 1024 * 1024 * 1024

-- | Where a node's own disk is, and the bytes that may be used of it.
localStoragePath :: Job OsPath
localStoragePath = pure "/tmp"

localStorageSize :: Int
localStorageSize = 10 * 1000 * 1000 * 1000
