{-# LANGUAGE OverloadedStrings #-}

-- | Where a build writes the time and memory of its tasks.
module BFSS.Build.Stats
  ( StatsDir(..)
  )
where

import BFSS.ToRelativePath       (ToRelativePath (..))

data StatsDir = MkStatsDir

instance ToRelativePath StatsDir where
  toRelativePath _ = "stats"
