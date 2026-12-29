{-# OPTIONS_GHC -fplugin=Hyperion.Static.Plugin #-}
{-# LANGUAGE TypeApplications #-}
{-# LANGUAGE ScopedTypeVariables #-}
{-# LANGUAGE DataKinds             #-}
{-# LANGUAGE DeriveAnyClass        #-}
{-# LANGUAGE DerivingStrategies    #-}
{-# LANGUAGE DuplicateRecordFields #-}
{-# LANGUAGE LambdaCase            #-}
{-# LANGUAGE NoFieldSelectors      #-}
{-# LANGUAGE OverloadedRecordDot   #-}
{-# LANGUAGE OverloadedStrings     #-}
{-# LANGUAGE StaticPointers        #-}

-- | What the tasks of a polynomial-SDP build share: the configuration every
-- task receives, the list of configurations the scheduler needs to build
-- any key of the graph, the size and thread estimates, and the facts about
-- a block that follow from the SDP key alone. Used by
-- "BFSS.Build.PolySdpWriter" and "BFSS.Build".
module BFSS.Build.Config
  ( PolySdpBuildConfig (..)
  , PolySdpBuildConfigs
  , polySdpBuildConfigs
    -- * Facts about a block
  , posMatKeyOf
  , blockInfo
  , blockSizeBound
  , blockTypes
  , blocksDir
  ) where

import BFSS.Build.DynamicalSolution      (DynamicalSolutionNumChunks)
import BFSS.Build.KinematicSolution      (KinematicRelationsChunkSize)
import BFSS.Build.PositiveMatrices       (ChunkedMatrixInfo,
                                          PositiveMatricesKey (..),
                                          positiveMatrixBlockSize,
                                          positiveMatrixBlockSizes,
                                          positiveMatrixChunkKeyMap)
import BFSS.Build.SingletVev             (SingletVevNumThreads)
import BFSS.Level                        (levelSlug)
import BFSS.PolySdp                      (PolySdpKey (..), PositiveMatrixType)
import BFSS.Tr                           (scanOpsSlug)
import Data.Aeson                        (ToJSON)
import Data.Binary                       (Binary)
import Data.Map.Strict                   qualified as Map
import GHC.Generics                      (Generic)
import Hyperion                          (Static (..))
import Hyperion.OsPath                   (OsPath, (</>))
import Hyperion.Scheduler.Task.HasConfig (Configs (..))

---------- Configuration ----------

-- | How a polynomial SDP is built: the configuration of every task of the
-- build, filled in by the programs. It sizes the tasks. The chunk tasks'
-- own configurations are fields here so that 'polySdpBuildConfigs' can list
-- them all for the scheduler. Where files live is not here: the resolver is
-- chosen by the program that runs the build, and the scheduler carries it.
data PolySdpBuildConfig = MkPolySdpBuildConfig
    -- | Operators per kinematic relation chunk ('KinematicRelationsChunkKey').
  { kinematicRelationsChunkSize :: KinematicRelationsChunkSize
  , dynamicalEquationsNumChunks :: DynamicalSolutionNumChunks
    -- | The blocks' chunk count ('PositiveMatricesKey.approxNumChunks').
  , posMatrixNumChunks    :: Int
    -- | Threads of the singlet zero-vev matrix task, which the singlet
    -- adjoint positivity block is conjugated by.
  , singletVevNumThreads  :: SingletVevNumThreads
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON, Static Binary)

-- | The configurations of every kind of task a build may contain, for
-- 'Hyperion.Scheduler.mkTaskMap'.
type PolySdpBuildConfigs =
  Configs '[KinematicRelationsChunkSize, DynamicalSolutionNumChunks, SingletVevNumThreads, PolySdpBuildConfig]

polySdpBuildConfigs :: PolySdpBuildConfig -> PolySdpBuildConfigs
polySdpBuildConfigs cfg =
  CCons cfg.kinematicRelationsChunkSize $ CCons cfg.dynamicalEquationsNumChunks $ CCons cfg.singletVevNumThreads $ CCons cfg CNil

---------- Facts about a block ----------

-- | The positive matrices of an SDP, chunked as the configuration says.
posMatKeyOf :: PolySdpBuildConfig -> PolySdpKey -> PositiveMatricesKey
posMatKeyOf cfg key = MkPositiveMatricesKey
  { level           = key.level
  , scanOps         = key.scanOps
  , polySdpType     = key.polySdpType
  , approxNumChunks = cfg.posMatrixNumChunks
  }

-- | A block's chunks; needs the configuration for the chunk count.
blockInfo :: PolySdpBuildConfig -> PolySdpKey -> PositiveMatrixType -> ChunkedMatrixInfo
blockInfo cfg key matType = positiveMatrixChunkKeyMap (posMatKeyOf cfg key) Map.! matType

-- | An upper bound on a block's dimension, a function of the SDP key alone:
-- the dimension of the raw block. The singlet adjoint block is smaller once
-- conjugated by the zero-vev matrix.
blockSizeBound :: PolySdpKey -> PositiveMatrixType -> Int
blockSizeBound key = positiveMatrixBlockSize key.level

-- | The blocks of an SDP, in the order they are written: a function of the
-- SDP key alone.
blockTypes :: PolySdpKey -> [PositiveMatrixType]
blockTypes key = Map.keys (positiveMatrixBlockSizes key.level key.polySdpType)

-- | Where the files of an SDP's blocks go, relative to the storage root.
blocksDir :: PolySdpKey -> OsPath
blocksDir key = "blocks" </> levelSlug key.level </> scanOpsSlug key.scanOps
