{-# LANGUAGE DeriveAnyClass        #-}
{-# LANGUAGE DerivingStrategies    #-}
{-# LANGUAGE DuplicateRecordFields #-}
{-# LANGUAGE LambdaCase            #-}
{-# LANGUAGE NoFieldSelectors      #-}
{-# LANGUAGE OverloadedRecordDot   #-}
{-# LANGUAGE OverloadedStrings     #-}

-- | The programs of the paper's figure of the allowed regions: for each value
-- of tr X^2, the upper and the lower bound on the paper's K, which is
-- -tr P^2 / 36 in the normalization of this code.
--
-- Up to level 10 no product of traces in the SDP has K, and one solve gives
-- each bound. At level 11 there are such products, and each bound is found
-- by bisection ("BFSS.Bound.Edge").
module BFSS.Programs.Bounds
  ( programs
    -- * For tests
  , pointKey
  , boundsOnK
  , isAllowed
  ) where

import BFSS.Bound                 (ObjectiveTerm (..))
import BFSS.Bound.Edge            (Bracket (..), Edge (..), Interval (..),
                                   Point (..), Side (..), findEdges)
import BFSS.Bound.Solve           (Solution (..), Solver)
import BFSS.Build                 (PolySdpBuildConfig (..))
import BFSS.Build.Reduction       (BoundKey (..), ReductionSolvers)
import BFSS.Level                 (Level)
import BFSS.PolySdp               (PolySdpKey (..), PolySdpType (..))
import BFSS.Programs.DefaultPathResolver (StorageStrategy)
import BFSS.Programs.Defaults     (defaultStorageStrategy, siteReductionSolvers,
                                   siteSolver)
import BFSS.Programs.BoundJobs    (BoundResult (..), BoundsBuild (..),
                                   BoundsSolve (..), Unsolved (..), askBounds,
                                   describeUnsolved, submitBoundsBuild, submitBoundsSolve)
import BFSS.Tr                    (trPP, trXX, trXXXX)
import Bootstrap.Math.FreeVect    (FreeVect, vec, (*^))
import Config                     qualified
import Control.Exception          (Exception (..), throwIO)
import Control.Monad              (unless)
import Control.Monad.IO.Class     (liftIO)
import Control.Monad.Reader       (local)
import Data.Aeson                 (ToJSON)
import Data.Bifunctor             (first)
import Data.Map.Strict            qualified as Map
import Data.Text                  (Text)
import Data.Text                  qualified as Text
import Data.Time.Clock            (NominalDiffTime)
import GHC.Generics               (Generic)
import Hyperion                   (ClusterEnv, ClusterProgram, JobNodes (..),
                                   WorkDir (..), clusterProgram,
                                   modifyJobOptions, setJobMemory, setJobNodes,
                                   setJobTime, withWorkDir)
import Hyperion.Log               qualified as Log
import Hyperion.OsPath            ((<.>), (</>))
import Hyperion.OsString          (fromString)
import Hyperion.Slurm             (SbatchOptions)
import Hyperion.Util              (hour)
import Hyperion.Util.EncodeFile   (encodeJsonFileAtomic)

programs :: [ClusterProgram]
programs =
  concat [ [boundsProgram level, testProgram level] | level <- [level5, level6, level7, level8, level9, level10] ]
  <> [edgesProgram level11, testEdgesProgram level11]

level5, level6, level7, level8, level9, level10, level11 :: LevelBounds
level5  = MkLevelBounds 5  level5Values smallBuild smallJob
level6  = MkLevelBounds 6  level6Values smallBuild smallJob
level7  = MkLevelBounds 7  level7Values smallBuild smallJob
level8  = MkLevelBounds 8  level7Values mediumBuild mediumJob
level9  = MkLevelBounds 9  level9Values mediumBuild mediumJob
level10 = MkLevelBounds 10 level9Values mediumBuild mediumJob
level11 = MkLevelBounds 11 level11Values largeBuild largeJob

-- | The values of tr X^2 at which the figure of the allowed regions in the
-- paper was computed, 18 times the paper's <tr X^2>. They are dense near the
-- tip of a region, the least tr X^2 that a level allows. Levels 7 and 8
-- allow the same region, and so do levels 9 and 10. The figure shows the
-- exact region for level 5. Its tip is at 18 * 9^(1/3) / 8 = 4.68018...
level5Values, level6Values, level7Values, level9Values, level11Values :: [Rational]
level5Values = 4.6802 : [4.75, 4.875 .. 18]
level6Values =
  [5.2856, 5.2871, 5.2901, 5.2951, 5.3051, 5.3251, 5.3551]
  <> [5.375, 5.5 .. 17] <> [17.25, 17.5 .. 18]
level7Values =
  [5.9271, 5.9286, 5.9316, 5.9366, 5.9466, 5.9766, 6.0266, 6.1266, 6.3266]
  <> [6, 6.125 .. 17] <> [17.25, 17.5 .. 18]
level9Values =
  [ 6.40206, 6.4021, 6.4022, 6.4023, 6.4025, 6.404, 6.407, 6.412, 6.422, 6.452, 6.502, 6.602, 6.802 ]
  <> [6.5, 6.625 .. 17] <> [17.25, 17.5 .. 18]
level11Values =
  [ 6.5455, 6.546, 6.547, 6.548, 6.55, 6.552, 6.555, 6.558, 6.56, 6.565, 6.57, 6.58, 6.6, 6.62, 6.65 ]
  <> [6.7, 6.75 .. 6.95] <> [7, 7.125 .. 8] <> [8.25, 8.5 .. 12] <> [12.5, 13 .. 18]

-- | The bounds of one level, how its build is divided into tasks, and the
-- job that builds it.
data LevelBounds = MkLevelBounds
  { level       :: Level
  , values      :: [Rational] -- ^ Of tr X^2.
  , buildConfig :: PolySdpBuildConfig
  , job         :: JobRequest
  }

-- | The bounds at all values.
boundsProgram :: LevelBounds -> ClusterProgram
boundsProgram =
  levelProgram "bounds" "at the values of tr X^2 in the paper's figure" Config.solverJob (4*hour)

-- | The bounds at two values only, to try the program. The solves are short,
-- so they go where the site runs tests.
testProgram :: LevelBounds -> ClusterProgram
testProgram bounds =
  levelProgram "test" "at tr X^2 = 8 and 12" (Config.testJob . Config.solverJob) (hour/2)
    bounds { values = [8, 12] }

-- | The same for a level that has products of traces with K.
edgesProgram, testEdgesProgram :: LevelBounds -> ClusterProgram
edgesProgram =
  levelEdgesProgram "bounds" "at the values of tr X^2 in the paper's figure" Config.solverJob (4*hour)
testEdgesProgram bounds =
  levelEdgesProgram "test" "at tr X^2 = 8 and 12" (Config.testJob . Config.solverJob) (hour/2)
    bounds { values = [8, 12] }

-- | Builds and reduces the bounds in one job, and solves them in another.
levelProgram
  :: Text -> Text -> (SbatchOptions -> SbatchOptions) -> NominalDiffTime -> LevelBounds -> ClusterProgram
levelProgram name which solveJob solveTime bounds =
  clusterProgram (name <> "_level" <> levelText) description settings $ \s -> do
    local (setJobRequest s.buildJob) $ submitBoundsBuild MkBoundsBuild
      { bounds          = s.bounds
      , buildConfig     = s.buildConfig
      , solvers         = s.reductionSolvers
      , storageStrategy = s.storageStrategy
      }
    local (setJobTime s.solveTime . modifyJobOptions solveJob) $ submitBoundsSolve MkBoundsSolve
      { bounds          = s.bounds
      , solver          = s.solver
      , storageStrategy = s.storageStrategy
      }
  where
    levelText = Text.pack (show bounds.level)
    description = "Upper and lower bounds on K = -tr P^2 / 36 at level " <> levelText <> ", " <> which
    settings = MkSettings
      { bounds           = keys
      , storageStrategy  = defaultStorageStrategy
      , buildConfig      = bounds.buildConfig
      , reductionSolvers = siteReductionSolvers
      , buildJob         = bounds.job
      , solver           = siteSolver
      , solveTime        = solveTime
      }
    keys = [ boundKey bounds.level value objective | value <- bounds.values, objective <- [minusK, k] ]

boundKey :: Level -> Rational -> FreeVect ObjectiveTerm Rational -> BoundKey
boundKey level value objective = MkBoundKey
  { polySdpKey = MkPolySdpKey
    { level       = level
    , chunkSize   = 1000
    , scanOps     = [trXX, trPP]
    , polySdpType = NormPositivity
    }
  , objective  = objective
  , scanValues = Map.fromList [(trXX, value)]
  }

-- | Finds the edges by bisection. It starts from the bounds of 'boundKey',
-- where the products of traces with K are free: a K beyond them is excluded.
--
-- Every step is a job that reduces the SDPs of all points and one that solves
-- them. What is in the store from an earlier run is not made again, and the
-- bisection goes the same way as before, so an interrupted one continues where
-- it stopped. Only an excluded point is given to SDPB again.
levelEdgesProgram
  :: Text -> Text -> (SbatchOptions -> SbatchOptions) -> NominalDiffTime -> LevelBounds -> ClusterProgram
levelEdgesProgram name which solveJob solveTime bounds =
  clusterProgram (name <> "_level" <> levelText) description settings $ \s -> do
    free <- solutionsOf s s.buildJob
      [ boundKey s.level value objective | value <- s.trXXValues, objective <- [k, minusK] ]
    let solutionAt value objective = first describeUnsolved (free Map.! boundKey s.level value objective)
        (unbounded, intervals) = Map.mapEither id $ Map.fromList
          [ (value, boundsOnK <$> solutionAt value k <*> solutionAt value minusK) | value <- s.trXXValues ]
    found <- findEdges s.width (areAllowed s) intervals
    withWorkDir (s.level, s.trXXValues, s.width) $ \workDir -> do
      let edgesFile = workDir.path </> "edges" <.> "json"
          edges = [ foundEdge edge bracket | (edge, Right bracket) <- Map.toList found ]
      encodeJsonFileAtomic edgesFile edges
      Log.info "Edges" edges
      Log.info "The edges are in" edgesFile
    let missing =
          [ (MkEdge { trXX = value, side = side }, why)
          | (value, why) <- Map.toList unbounded, side <- [Lower, Upper] ]
          <> [ (edge, why) | (edge, Left why) <- Map.toList found ]
    unless (null missing) $ liftIO $ throwIO (MkMissingEdges missing)
  where
    levelText = Text.pack (show bounds.level)
    description = "Upper and lower edges of the allowed K = -tr P^2 / 36 at level " <> levelText
      <> ", with exact products of traces with K, " <> which
    settings = MkEdgeSettings
      { level            = bounds.level
      , trXXValues       = bounds.values
      , width            = 1/100000
      , storageStrategy  = defaultStorageStrategy
      , buildConfig      = bounds.buildConfig
      , reductionSolvers = siteReductionSolvers
      , buildJob         = bounds.job
      , reductionJob     = mediumJob
      , solver           = siteSolver
      , solveTime        = solveTime
      }

    areAllowed s points = do
      solutions <- solutionsOf s s.reductionJob (map (pointKey s.level) points)
      pure $ Map.fromList
        [ (point, isAllowed (solutions Map.! pointKey s.level point)) | point <- points ]

    solutionsOf s job keys = do
      local (setJobRequest job) $ submitBoundsBuild MkBoundsBuild
        { bounds          = keys
        , buildConfig     = s.buildConfig
        , solvers         = s.reductionSolvers
        , storageStrategy = s.storageStrategy
        }
      results <- local (setJobTime s.solveTime . modifyJobOptions solveJob) $ askBounds MkBoundsSolve
        { bounds          = keys
        , solver          = s.solver
        , storageStrategy = s.storageStrategy
        }
      pure (Map.fromList [ (result.bound, result.solution) | result <- results ])

-- | Whether the point of a 'pointKey' is allowed, or why it is not known.
isAllowed :: Either Unsolved Solution -> Either Text Bool
isAllowed = \case
  Right _               -> Right True
  Left NoSolutionExists -> Right False
  Left (Failed why)     -> Left why

-- | The interval between the least K and the greatest one, from the
-- solutions that minimize K and -K.
boundsOnK :: Solution -> Solution -> Interval
boundsOnK leastK leastMinusK = MkInterval
  { lower = toRational leastK.primalObjective
  , upper = negate (toRational leastMinusK.primalObjective)
  }

-- | The SDP that has a solution exactly if a point is allowed. It has to
-- minimize something, and tr X^4 is a good choice: it is the trace of a square,
-- which positivity bounds from below, so that the least value exists.
pointKey :: Level -> Point -> BoundKey
pointKey level point = (boundKey level point.trXX (vec (ObjTr trXXXX)))
  { scanValues = Map.fromList [(trXX, point.trXX), (trPP, -36 * point.k)] }

-- | An edge as the results list it. It lies between the last two values, or
-- is one of them.
data FoundEdge = MkFoundEdge
  { trXX      :: Double -- ^ The value of tr X^2.
  , side      :: Side
  , excludedK :: Double
  , allowedK  :: Double
  }
  deriving stock (Show, Generic)
  deriving anyclass (ToJSON)

foundEdge :: Edge -> Bracket -> FoundEdge
foundEdge edge bracket = MkFoundEdge
  { trXX      = fromRational edge.trXX
  , side      = edge.side
  , excludedK = fromRational bracket.excluded
  , allowedK  = fromRational bracket.allowed
  }

-- | Edges that were not found, each with the reason.
newtype MissingEdges = MkMissingEdges [(Edge, Text)]
  deriving stock Show

instance Exception MissingEdges where
  displayException (MkMissingEdges missing) = unlines $
    (show (length missing) <> " edges are not found:")
    : [ show edge.side <> " edge at tr X^2 = " <> show (fromRational edge.trXX :: Double) <> ": " <> Text.unpack why
      | (edge, why) <- missing ]

-- | A solve minimizes its objective. The least K is the lower bound, and the
-- least -K is minus the upper bound.
k, minusK :: FreeVect ObjectiveTerm Rational
k      = (-1/36) *^ vec (ObjTr trPP)
minusK = (1/36) *^ vec (ObjTr trPP)

-- | The bounds of a program, how it builds them and how it solves them.
data Settings = MkSettings
  { bounds           :: [BoundKey]
  , storageStrategy  :: StorageStrategy
  , buildConfig      :: PolySdpBuildConfig
  , reductionSolvers :: ReductionSolvers
  , buildJob         :: JobRequest
  , solver           :: Solver
    -- | Of the job that solves all bounds.
  , solveTime        :: NominalDiffTime
  }
  deriving stock (Generic)
  deriving anyclass (ToJSON)

-- | The edges of a program, how it builds and solves their bounds.
data EdgeSettings = MkEdgeSettings
  { level            :: Level
  , trXXValues       :: [Rational]
    -- | Of the interval that contains an edge, in K. The smallest one in the
    -- paper's figure is 1/100000, near the tip.
  , width            :: Rational
  , storageStrategy  :: StorageStrategy
  , buildConfig      :: PolySdpBuildConfig
  , reductionSolvers :: ReductionSolvers
    -- | Of the job that also builds the SDP.
  , buildJob         :: JobRequest
    -- | Of the later jobs, which only reduce it for other values.
  , reductionJob     :: JobRequest
  , solver           :: Solver
    -- | Of a job that solves the bounds of one round.
  , solveTime        :: NominalDiffTime
  }
  deriving stock (Generic)
  deriving anyclass (ToJSON)

-- | What a job asks Slurm for. The rest is in the site's "Config".
data JobRequest = MkJobRequest
  { nodes     :: JobNodes
  , memory    :: JobMemory -- ^ On each node.
  , time      :: NominalDiffTime
  }
  deriving stock (Generic)
  deriving anyclass (ToJSON)

data JobMemory = AllMemory | Gigabytes Int
  deriving stock (Generic)
  deriving anyclass (ToJSON)

setJobRequest :: JobRequest -> ClusterEnv -> ClusterEnv
setJobRequest job =
  setJobNodes job.nodes . setJobMemory memory . setJobTime job.time
  where
    memory = case job.memory of
      Gigabytes n -> fromString (show n <> "G")
      -- This is how Slurm is asked for it.
      AllMemory   -> "0"

smallJob, mediumJob, largeJob :: JobRequest
smallJob = MkJobRequest
  { nodes     = MkJobNodes { nodes = 1, tasksPerNode = 32 }
  , memory    = Gigabytes 64
  , time      = 2*hour
  }
mediumJob = MkJobRequest
  { nodes     = MkJobNodes { nodes = 1, tasksPerNode = 32 }
  , memory    = Gigabytes 128
  , time      = 4*hour
  }
largeJob = MkJobRequest
  { nodes     = MkJobNodes { nodes = 2, tasksPerNode = 64 }
  , memory    = AllMemory
  , time      = 24*hour
  }

smallBuild, mediumBuild, largeBuild :: PolySdpBuildConfig
smallBuild = MkPolySdpBuildConfig
  { kinematicRelationsChunkSize = 200
  , dynamicalEquationsNumChunks = 32
  , posMatrixNumChunks          = 32
  , singletVevNumThreads        = 16
  }
mediumBuild = MkPolySdpBuildConfig
  { kinematicRelationsChunkSize = 200
  , dynamicalEquationsNumChunks = 64
  , posMatrixNumChunks          = 64
  , singletVevNumThreads        = 16
  }
largeBuild = MkPolySdpBuildConfig
  { kinematicRelationsChunkSize = 400
  , dynamicalEquationsNumChunks = 512
  , posMatrixNumChunks          = 512
  , singletVevNumThreads        = 64
  }
