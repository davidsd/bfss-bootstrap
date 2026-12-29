{-# OPTIONS_GHC -fplugin=Hyperion.Static.Plugin #-}
{-# LANGUAGE DataKinds             #-}
{-# LANGUAGE DeriveAnyClass        #-}
{-# LANGUAGE DerivingStrategies    #-}
{-# LANGUAGE DuplicateRecordFields #-}
{-# LANGUAGE LambdaCase            #-}
{-# LANGUAGE OverloadedRecordDot   #-}
{-# LANGUAGE OverloadedStrings     #-}
{-# LANGUAGE ScopedTypeVariables   #-}
{-# LANGUAGE StaticPointers        #-}
{-# LANGUAGE TypeApplications      #-}

-- | Building and solving bounds from a program: this is where the
-- resolver is chosen. "BFSS.Build" works for any resolver; here it is the
-- 'DefaultPathResolver' with a storage strategy.
module BFSS.Programs.BoundJobs
  ( BoundsBuild (..)
  , submitBoundsBuild
  , BoundsSolve (..)
  , submitBoundsSolve
  , BoundResult (..)
  , Unsolved (..)
  , describeUnsolved
  , askBounds
  ) where

import BFSS.Build                        (PolySdpBuildConfig, buildBounds)
import BFSS.Bound.Solve                  (Solution, SolveError (..), Solver)
import BFSS.Build.Reduction              (BoundKey (..), NotReduced,
                                          ReductionSolvers, solveBound)
import BFSS.Programs.DefaultPathResolver (DefaultPathResolver, StorageStrategy)
import BFSS.Programs.Defaults            (getLocalStorage, mkPathResolver)
import Control.Exception                 (Exception (..), Handler (..), catches,
                                          throwIO)
import Control.Monad                     (unless)
import Control.Monad.IO.Class            (liftIO)
import Data.Traversable                  (for)
import Data.Aeson                        (ToJSON)
import Data.Binary                       (Binary)
import Data.Map.Strict                   qualified as Map
import Data.Text                         (Text)
import Data.Text                         qualified as Text
import GHC.Generics                      (Generic)
import Hyperion                          (Cluster, Job, Static (..),
                                          WorkDir (..), cAp, cPure,
                                          remoteEvalJob, withWorkDir)
import Hyperion.Log                      qualified as Log
import Hyperion.OsPath                   ((<.>), (</>))
import Hyperion.Program                  (ProgramError)
import Hyperion.Util.EncodeFile          (encodeJsonFileAtomic)
import Hyperion.Scheduler                (PathResolver (..))

-- | A build of bounds: the polynomial SDPs they need, each built once, and
-- the exact reduction of every bound ("BFSS.Build.Reduction").
data BoundsBuild = MkBoundsBuild
  { bounds          :: [BoundKey]
  , buildConfig     :: PolySdpBuildConfig
  , solvers         :: ReductionSolvers
  , storageStrategy :: StorageStrategy
  } deriving (Generic, Binary, ToJSON, Static Binary)

-- | 'buildBounds' at the default resolver; top-level so that it can be
-- referenced with @static@.
buildBoundsJob :: BoundsBuild -> Job DefaultPathResolver -> Job ()
buildBoundsJob build getResolver = do
  localStorage <- getLocalStorage
  buildBounds build.buildConfig build.solvers (Just localStorage) getResolver build.bounds

submitBoundsBuild :: BoundsBuild -> Cluster ()
submitBoundsBuild build =
  withWorkDir build.bounds $ \workDir ->
    remoteEvalJob $
      static buildBoundsJob
      `cAp` cPure build
      `cAp` (static mkPathResolver `cAp` cPure build.storageStrategy `cAp` cPure workDir.path)

-- | A solve of bounds that are built, one after the other in one job.
data BoundsSolve = MkBoundsSolve
  { bounds          :: [BoundKey]
  , solver          :: Solver
  , storageStrategy :: StorageStrategy
  } deriving (Generic, Binary, ToJSON, Static Binary)

-- | A bound and its solution, the least value of the bound's objective, or
-- the reason why it has none.
data BoundResult = MkBoundResult
  { bound    :: BoundKey
  , solution :: Either Unsolved Solution
  } deriving (Generic, Binary, ToJSON, Static Binary)

-- | Why a bound has no solution.
data Unsolved
  = NoSolutionExists
  | -- | It is not known whether there is one. The text says what went wrong.
    Failed Text
  deriving (Show, Generic, Binary, ToJSON)

describeUnsolved :: Unsolved -> Text
describeUnsolved = \case
  NoSolutionExists -> Text.pack (displayException NoSolution)
  Failed why       -> why

-- | Bounds without a solution, each with the reason.
newtype UnsolvedBounds = MkUnsolvedBounds [(BoundKey, Unsolved)]
  deriving stock Show

instance Exception UnsolvedBounds where
  displayException (MkUnsolvedBounds unsolved) = unlines $
    (show (length unsolved) <> " bounds are not solved:")
    : [ show (Map.toList bound.scanValues) <> ", objective " <> show bound.objective <> ": "
          <> Text.unpack (describeUnsolved why)
      | (bound, why) <- unsolved ]

-- | Solves the bounds that have no solution yet and writes all solutions to
-- @solutions.json@ in the work directory. A bound that was not reduced or that SDPB cannot solve
-- does not keep the others from being solved. Top-level so that it can be
-- referenced with @static@.
solveBoundsJob :: BoundsSolve -> WorkDir -> Job DefaultPathResolver -> Job [BoundResult]
solveBoundsJob s workDir getResolver = do
  resolver <- getResolver
  results <- for s.bounds $ \bound -> do
    result <- liftIO $ fmap Right (solveBound s.solver (resolvePath resolver) bound) `catches`
      [ Handler $ \(e :: NotReduced)   -> pure (failed e)
      , Handler $ \(e :: SolveError)   -> pure $ case e of
          NoSolution -> Left NoSolutionExists
          _          -> failed e
      , Handler $ \(e :: ProgramError) -> pure (failed e)
      ]
    case result of
      Left why       -> Log.warn "Not solved" (bound, why)
      Right solution -> Log.info "Solution" (bound, solution)
    pure MkBoundResult { bound = bound, solution = result }
  let solutionsFile = workDir.path </> "solutions" <.> "json"
  encodeJsonFileAtomic solutionsFile results
  Log.info "Solutions" solutionsFile
  pure results
  where
    failed e = Left (Failed (Text.pack (displayException e)))

-- | Solves the bounds in one job. A bound without a solution is an error,
-- once all are done.
submitBoundsSolve :: BoundsSolve -> Cluster ()
submitBoundsSolve s = do
  results <- askBounds s
  let unsolved = [ (result.bound, why) | result <- results, Left why <- [result.solution] ]
  unless (null unsolved) $ liftIO $ throwIO (MkUnsolvedBounds unsolved)

-- | Solves the bounds in one job and returns what became of each.
askBounds :: BoundsSolve -> Cluster [BoundResult]
askBounds s =
  withWorkDir s.bounds $ \workDir ->
    remoteEvalJob $
      static solveBoundsJob
      `cAp` cPure s
      `cAp` cPure workDir
      `cAp` (static mkPathResolver `cAp` cPure s.storageStrategy `cAp` cPure workDir.path)
