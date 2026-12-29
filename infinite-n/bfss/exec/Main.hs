-- | The programs that submit Slurm jobs for the bounds of the paper
-- ("BFSS.Programs.Bounds").
module Main
  ( main
  ) where

import BFSS.Programs.Bounds   qualified as Bounds
import BFSS.Programs.Defaults (reductionPrograms)
import Config                 (config, staticConfig)
import Hyperion               (clusterProgramsMain)
import Hyperion.RunRecord     (Code (..), Installation (..))

main :: IO ()
main = clusterProgramsMain config staticConfig installation Bounds.programs
  where
    installation = MkInstallation
      { code             = NotRecorded
      , externalPrograms = reductionPrograms
      }
