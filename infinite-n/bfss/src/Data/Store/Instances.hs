{-# LANGUAGE DerivingStrategies         #-}
{-# LANGUAGE FlexibleInstances          #-}
{-# LANGUAGE GeneralizedNewtypeDeriving #-}
{-# LANGUAGE StandaloneDeriving         #-}
{-# OPTIONS_GHC -Wno-orphans #-}

-- | Orphan 'Store' instances for types we do not own.
--
-- Each instance records where it should move to in order to stop being an
-- orphan.
module Data.Store.Instances () where

import Data.MultiSet      (MultiSet)
import Data.MultiSet      qualified as MultiSet
import Data.Store         (Size (..), Store (..))
import Data.Store.Internal (getSize)
import Hyperion.OsString  (OsString)
import Hyperion.OsString  qualified as OsString
import Data.String        (fromString)

-- | MOVE TO: the @os-string@ package, or @Hyperion.OsString@.
--
-- Encoded via 'String'. That is exact for the values we serialize -- SDP chunk
-- labels, which are generated as ASCII by 'fromString' (see
-- 'BFSS.PolySdp.Format.chunkLabel') -- but 'OsString.toString' is not byte-faithful for
-- arbitrary non-UTF-8 platform strings, so this should not be reused for
-- general paths without revisiting it.
instance Store OsString where
  size = case size :: Size String of
    ConstSize n -> ConstSize n
    VarSize f   -> VarSize (f . OsString.toString)
  poke = poke . OsString.toString
  peek = fromString <$> peek

-- | Stored as its occurrence list.
instance Store a => Store (MultiSet a) where
  size = VarSize (getSize . MultiSet.toAscOccurList)
  poke = poke . MultiSet.toAscOccurList
  peek = MultiSet.fromDistinctAscOccurList <$> peek
