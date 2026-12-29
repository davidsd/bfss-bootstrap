{-# LANGUAGE UndecidableInstances #-}
{-# LANGUAGE FlexibleContexts #-}
{-# LANGUAGE ScopedTypeVariables #-}
{-# LANGUAGE TypeApplications #-}
{-# LANGUAGE FlexibleInstances #-}
{-# OPTIONS_GHC -fplugin=Hyperion.Static.Plugin #-}
{-# LANGUAGE DeriveAnyClass      #-}
{-# LANGUAGE LambdaCase          #-}
{-# LANGUAGE NoFieldSelectors    #-}
{-# LANGUAGE OverloadedRecordDot #-}
{-# LANGUAGE StaticPointers      #-}

-- | The path of a file from its key: one of three folders, by the kind of the
-- file ('StorageStrategy'), then the key's own path
-- ("BFSS.ToRelativePath").
module BFSS.Programs.DefaultPathResolver
  ( DefaultPathResolver
  , PathResolverWithStrategy(..)
  , StorageStrategy(..)
  , StorageType(..)
  , ToStorageType(..)
  ) where

import BFSS.Build.DynamicalSolution (DynamicalEquationsChunkKey (..),
                                     DynamicalShardKey (..))
import BFSS.Build.KinematicSolution (KinematicGroupKey (..),
                                     KinematicRelationsChunkKey (..),
                                     KinematicShardKey (..))
import BFSS.Build.PolySdpWriter     (BlockSummaryKey, FinishedBlockKey,
                                     PolySdpChunkKey, PolySdpInfoJsonKey,
                                     PolySdpInfoKey)
import BFSS.Build.PositiveMatrices  (PositiveMatrixChunkKey (..))
import BFSS.Build.Reduction (BoundFileKey)
import BFSS.Build.SingletVev        (SingletOpsZeroVevMatrixKey)
import BFSS.Build.Stats             (StatsDir)
import BFSS.ToRelativePath          (ToRelativePath (..))
import BFSS.PolySdp                 (PolySdpKey)
import Data.Aeson                   (FromJSON, ToJSON)
import Data.Binary                  (Binary)
import GHC.Generics                 (Generic)
import Hyperion                     (Static (..))
import Hyperion.OsPath              (OsPath, (</>))
import Hyperion.Scheduler           (PathResolver (..))

-- | Where a kind of file lives. Not indexed by the key: where the files
-- go depends on the kind of key alone, not on the numbers an SDP's keys
-- carry.
data StorageType
  = Local
  | Global
  | Persistent
  deriving (Eq, Ord, Show, Generic, Binary, ToJSON, FromJSON, Static Binary)

data PathResolverWithStrategy s = MkPathResolverWithStrategy
  { persistentDir   :: OsPath
  , globalDir       :: OsPath
  , localDir        :: OsPath
  , storageStrategy :: s
  }
  deriving (Eq, Ord, Show, Generic, Binary, ToJSON, FromJSON, Static Binary)

class ToStorageType s k where
  toStorageType :: s -> k -> StorageType

instance (ToRelativePath k, ToStorageType s k) => PathResolver (PathResolverWithStrategy s) k where
  resolvePath resolver key =
    storageDir </> toRelativePath key
    where
      storageTypeForKey = toStorageType resolver.storageStrategy key
      storageDir = case storageTypeForKey of
        Local      -> resolver.localDir
        Global     -> resolver.globalDir
        Persistent -> resolver.persistentDir

type DefaultPathResolver = PathResolverWithStrategy StorageStrategy

data StorageStrategy = MkStorageStrategy
  { kinematicRelationsChunkStorage :: StorageType
  , kinematicGroupStorage          :: StorageType
  , kinematicShardStorage          :: StorageType
  , dynamicalEquationsChunkStorage :: StorageType
  , dynamicalShardStorage          :: StorageType
  , positiveMatrixChunkStorage     :: StorageType
  , finishedBlockStorage           :: StorageType
  , blockSummaryStorage            :: StorageType
  , singletOpsZeroVevMatrixStorage :: StorageType
  , polySdpStorage                 :: StorageType
  , boundStorage                   :: StorageType
  , statsStorage                   :: StorageType
  }
  deriving (Eq, Ord, Show, Generic, Binary, ToJSON, FromJSON, Static Binary)

instance ToStorageType StorageStrategy KinematicRelationsChunkKey where
  toStorageType strategy _ = strategy.kinematicRelationsChunkStorage

instance ToStorageType StorageStrategy KinematicGroupKey where
  toStorageType strategy _ = strategy.kinematicGroupStorage

instance ToStorageType StorageStrategy KinematicShardKey where
  toStorageType strategy _ = strategy.kinematicShardStorage

instance ToStorageType StorageStrategy DynamicalEquationsChunkKey where
  toStorageType strategy _ = strategy.dynamicalEquationsChunkStorage

instance ToStorageType StorageStrategy DynamicalShardKey where
  toStorageType strategy _ = strategy.dynamicalShardStorage

instance ToStorageType StorageStrategy PositiveMatrixChunkKey where
  toStorageType strategy _ = strategy.positiveMatrixChunkStorage

instance ToStorageType StorageStrategy FinishedBlockKey where
  toStorageType strategy _ = strategy.finishedBlockStorage

instance ToStorageType StorageStrategy BlockSummaryKey where
  toStorageType strategy _ = strategy.blockSummaryStorage

instance ToStorageType StorageStrategy SingletOpsZeroVevMatrixKey where
  toStorageType strategy _ = strategy.singletOpsZeroVevMatrixStorage

instance ToStorageType StorageStrategy PolySdpKey where
  toStorageType strategy _ = strategy.polySdpStorage

-- The files of the SDP directory (info.bin, info.json and the chunks) live
-- where the PolySdpKey does: the SDP directory is the product.
instance ToStorageType StorageStrategy PolySdpInfoKey where
  toStorageType strategy _ = strategy.polySdpStorage

instance ToStorageType StorageStrategy PolySdpInfoJsonKey where
  toStorageType strategy _ = strategy.polySdpStorage

instance ToStorageType StorageStrategy PolySdpChunkKey where
  toStorageType strategy _ = strategy.polySdpStorage

instance ToStorageType StorageStrategy BoundFileKey where
  toStorageType strategy _ = strategy.boundStorage

instance ToStorageType StorageStrategy StatsDir where
  toStorageType strategy _ = strategy.statsStorage

deriving instance Static (PathResolver DefaultPathResolver KinematicRelationsChunkKey)
deriving instance Static (PathResolver DefaultPathResolver KinematicGroupKey)
deriving instance Static (PathResolver DefaultPathResolver KinematicShardKey)
deriving instance Static (PathResolver DefaultPathResolver DynamicalEquationsChunkKey)
deriving instance Static (PathResolver DefaultPathResolver DynamicalShardKey)
deriving instance Static (PathResolver DefaultPathResolver PositiveMatrixChunkKey)
deriving instance Static (PathResolver DefaultPathResolver FinishedBlockKey)
deriving instance Static (PathResolver DefaultPathResolver BlockSummaryKey)
deriving instance Static (PathResolver DefaultPathResolver PolySdpInfoKey)
deriving instance Static (PathResolver DefaultPathResolver PolySdpInfoJsonKey)
deriving instance Static (PathResolver DefaultPathResolver PolySdpChunkKey)
deriving instance Static (PathResolver DefaultPathResolver BoundFileKey)
deriving instance Static (PathResolver DefaultPathResolver SingletOpsZeroVevMatrixKey)
deriving instance Static (PathResolver DefaultPathResolver PolySdpKey)
