-- | Where the file of a key is, within the folder that the storage strategy
-- gives its kind ("BFSS.Programs.DefaultPathResolver").
module BFSS.ToRelativePath
  ( ToRelativePath (..)
  ) where

import Hyperion.OsPath (OsPath)

class ToRelativePath a where
  toRelativePath :: a -> OsPath
