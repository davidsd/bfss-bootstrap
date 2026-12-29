{-# OPTIONS_GHC -fplugin=Hyperion.Static.Plugin #-}
{-# LANGUAGE ApplicativeDo         #-}
{-# LANGUAGE DataKinds             #-}
{-# LANGUAGE DeriveAnyClass        #-}
{-# LANGUAGE DerivingStrategies    #-}
{-# LANGUAGE DuplicateRecordFields #-}
{-# LANGUAGE LambdaCase            #-}
{-# LANGUAGE NoFieldSelectors      #-}
{-# LANGUAGE OverloadedRecordDot   #-}
{-# LANGUAGE OverloadedStrings     #-}
{-# LANGUAGE StaticPointers        #-}
{-# LANGUAGE TypeFamilies          #-}
{-# LANGUAGE UndecidableInstances  #-}

-- | The last stage of a build: the exact facial reduction of one bound
-- ("ExactFR"). One task per bound ('BoundKey'). It reads the polynomial SDP
-- of the level, puts in the values of the scan operators, reduces the
-- result, and writes the files of the bound ('BoundFile'): the program before
-- the reduction, the certificate, and the reduced program in two forms. The
-- first two are what the separate checker @exact-fr-check@ reads.
--
-- The last file is the outcome. A reduction that cannot be finished, or that
-- proves that no bound exists, writes only this one, with the reason, and so
-- does not end the build of the other bounds. The next build tries an
-- unfinished one again ('forgetUnfinished'). A solver that does not work,
-- because it cannot be started, say, ends the task with an error and leaves
-- no outcome. A reduction that was cut off so or interrupted continues from
-- its last step.
module BFSS.Build.Reduction
  ( BoundKey (..)
  , BadBound (..)
  , checkBound
  , BoundFile (..)
  , BoundFileKey (..)
  , ReductionSolvers (..)
  , NotReduced (..)
  , solveBound
  , forgetUnfinished
    -- * For tests
  , Outcome (..)
  , reduceBound
  ) where

import BFSS.Bound                 (ObjectiveTerm (..))
import BFSS.Bound.Problem         (boundProblem)
import BFSS.Bound.Solve           (Solution, Solver, solve, writeSdpa)
import BFSS.Build.Config          (blockTypes)
import BFSS.Build.Estimates       (BuildTask (..), reductionThreads)
import BFSS.Build.PolySdpWriter   (PolySdpChunkKey, PolySdpInfoKey (..),
                                   chunkKeysOf)
import BFSS.ToRelativePath        (ToRelativePath (..))
import BFSS.Level                 (levelSlug)
import BFSS.PolySdp               (PolySdpKey (..), PolySdpType (..),
                                   polySdpTypeSlug)
import BFSS.PolySdp.Format        (PolySdpInfo (..))
import BFSS.PositivityBlocks      (eigenvalueDummyOp)
import BFSS.Tr                    (Tr)
import Bootstrap.Math.FreeVect    (FreeVect)
import Bootstrap.Math.FreeVect    qualified as FreeVect
import Control.Exception          (Exception (..), throwIO)
import Control.Monad              (unless, when)
import Control.Monad.IO.Class     (liftIO)
import Data.Aeson                 (FromJSON, ToJSON)
import Data.Aeson                 qualified as Aeson
import Data.Binary                (Binary)
import Data.Map.Strict            (Map)
import Data.Map.Strict            qualified as Map
import Data.Text                  (Text)
import Data.Text                  qualified as Text
import ExactFR                    (Command (..), Problem, Reduction (..),
                                   ReductionResult (..), Solvers (..), reduce,
                                   writeCertificate, writeProblem)
import GHC.Generics               (Generic)
import Hyperion                   (Process, Static (..))
import Hyperion.Util.ToPath      (hashBasePath)
import Hyperion.Log               qualified as Log
import Hyperion.OsPath            (OsPath, takeDirectory, (<.>), (</>))
import Hyperion.OsString          (fromString)
import Hyperion.OsString          qualified as OsString
import Hyperion.Program           (Program (..))
import Hyperion.Util.EncodeFile   (encodeJsonFileAtomic, writeFileAtomic)
import Hyperion.Scheduler         (DepKeys, FetchesPath, NumCPUs, TaskKey (..),
                                   TaskKind (..), ToFileStatKey, ReadValue (..), getPath)
import System.Directory.OsPath    (createDirectoryIfMissing, doesFileExist,
                                   removeFile)

-- | One bound: the level's polynomial SDP, the values of scan operators
-- (tr X^2, say), and the objective to minimize, a combination of the
-- expectation values that are left. An upper bound on an expectation value
-- is a lower bound on minus it.
--
-- The SDP is linear in the expectation values but for the products of
-- traces, which are variables of their own, tied to their factors only by
-- the relaxation block ('BFSS.Bound.relaxationBlock'). For a scan operator
-- A, that is a weaker condition than the true one, @<A A> = <A>^2@ and
-- @<A B> = <A> <B>@. With a value for A these hold exactly. So with
-- values for all scan operators, the SDP has a solution exactly if it allows
-- this point. A bound on one of them, with its products free, only encloses the
-- allowed values.
data BoundKey = MkBoundKey
  { polySdpKey :: PolySdpKey
  , objective  :: FreeVect ObjectiveTerm Rational
  , scanValues :: Map Tr Rational
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON, Static Binary, Static TaskKey, ToFileStatKey)

-- | What is wrong with a bound, as far as its key alone can tell.
data BadBound
  = EmptyObjective
    -- | The bound also gives this expectation value.
  | ObjectiveHasValue Tr
    -- | The SDP was not made for a value of this operator, so it may have
    -- been expressed by others.
  | ValueOfNoScanOperator Tr
  deriving stock Show

instance Exception BadBound where
  displayException = \case
    EmptyObjective       -> "The bound has no objective."
    ObjectiveHasValue tr -> "The objective has " <> show tr <> ", whose value is given."
    ValueOfNoScanOperator tr -> "There is a value for " <> show tr <> ", which is not a scan operator of the SDP."

checkBound :: BoundKey -> Either BadBound ()
checkBound key
  | null terms        = Left EmptyObjective
  | tr : _ <- valued  = Left (ObjectiveHasValue tr)
  | tr : _ <- unknown = Left (ValueOfNoScanOperator tr)
  | otherwise         = Right ()
  where
    terms = map fst (FreeVect.toList key.objective)
    valued = [ tr | ObjTr tr <- terms, tr `Map.member` key.scanValues ]
    unknown = filter (`notElem` scanOps) (Map.keys key.scanValues)
    scanOps = key.polySdpKey.scanOps <> case key.polySdpKey.polySdpType of
      AdjointGapBound _ -> [eigenvalueDummyOp]
      _                 -> []

instance ToRelativePath BoundKey where
  toRelativePath key =
    "bounds"
    </> levelSlug key.polySdpKey.level
    </> polySdpTypeSlug key.polySdpKey.polySdpType
    </> hashBasePath "bound" key

data BoundFile
  = -- | Whether the bound is reduced. The other files exist if it is.
    ReductionOutcome
  | FullProblem
  | ReductionCertificate
  | ReducedProblem
    -- | The reduced program in the form that SDPB reads.
  | ReducedSdpa
  deriving (Eq, Ord, Show, Enum, Bounded, Generic, Binary, ToJSON)

data BoundFileKey = MkBoundFileKey
  { bound :: BoundKey
  , file  :: BoundFile
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON, Static Binary, ToFileStatKey)

instance ToRelativePath BoundFileKey where
  toRelativePath key = toRelativePath key.bound </> boundFileName key.file

boundFileName :: BoundFile -> OsPath
boundFileName = \case
  ReductionOutcome     -> "outcome" <.> "json"
  FullProblem          -> "full" <.> "qsdp"
  ReductionCertificate -> "certificate" <.> "qcert"
  ReducedProblem       -> "reduced" <.> "qsdp"
  ReducedSdpa          -> "reduced" <.> "dat-s"

data Outcome
  = IsReduced
  | -- | Proved: the equations of the dual program have no solution.
    NoBoundExists
  | -- | The reason why not: SDPB found no solution at any precision, say.
    IsUnfinished Text
  deriving stock (Eq, Show, Generic)
  deriving anyclass (ToJSON, FromJSON)

-- | The programs that suggest the steps of a reduction. Every step is then
-- checked exactly, so they cannot make a result wrong.
data ReductionSolvers = MkReductionSolvers
  { highs  :: Program
  , sdpb   :: Program
    -- | Open MPI's, to start 'sdpb' as one process for each core of the
    -- task. Without it, 'sdpb' runs as one process.
  , mpirun :: Maybe Program
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON, Static Binary)

type instance DepKeys BoundKey = '[PolySdpInfoKey, PolySdpChunkKey]

reductionTask
  :: ( Applicative f, FetchesPath BoundFileKey f, FetchesPath PolySdpInfoKey f
     , FetchesPath PolySdpChunkKey f )
  => NumCPUs -> ReductionSolvers -> BoundKey -> f (Process ())
reductionTask numCores solvers key = do
  infoPath <- getPath infoKey
  chunkPaths <- traverse getPath chunkKeys
  -- The scheduler expects every file that it knows of from a finished task, so
  -- it knows only of the one that is always written.
  outcomePath <- getPath (MkBoundFileKey key ReductionOutcome)
  pure $ liftIO $ do
    info <- readValue infoKey infoPath
    unless (info.key == key.polySdpKey) $ throwIO (WrongPolySdp infoPath)
    chunks <- sequence (zipWith readValue chunkKeys chunkPaths)
    problem <- either throwIO pure (boundProblem key.objective key.scanValues info chunks)
    reduceBound
      MkSolvers { highs = toCommand solvers.highs, sdpb = sdpbCommand numCores solvers }
      (takeDirectory outcomePath) key problem
  where
    infoKey = MkPolySdpInfoKey { polySdpKey = key.polySdpKey }
    chunkKeys = concatMap (chunkKeysOf key.polySdpKey) (blockTypes key.polySdpKey)

-- | Reduces the problem of a bound and writes the bound's files to the folder,
-- the outcome last.
reduceBound :: Solvers -> OsPath -> BoundKey -> Problem -> IO ()
reduceBound solvers boundFolder key problem = do
  createDirectoryIfMissing True folder
  result <- reduce solvers Log.text folder problem
  case result of
    Reduced reduction -> do
      write (`writeProblem` problem) (pathOf FullProblem)
      write (`writeCertificate` reduction.certificate) (pathOf ReductionCertificate)
      write (`writeProblem` reduction.reducedProblem) (pathOf ReducedProblem)
      write (`writeSdpa` reduction.reducedProblem) (pathOf ReducedSdpa)
      encodeJsonFileAtomic (pathOf ReductionOutcome) IsReduced
    DualInfeasible _ -> do
      Log.warn "No bound exists" key
      encodeJsonFileAtomic (pathOf ReductionOutcome) NoBoundExists
    Unresolved why _ -> do
      Log.warn "The reduction is not finished" (key, why)
      encodeJsonFileAtomic (pathOf ReductionOutcome) (IsUnfinished why)
  where
    folder = boundFolder </> "reduction"
    pathOf file = boundFolder </> boundFileName file
    write toPath = writeFileAtomic (toPath . fromString)

-- | SDPB on this many cores of the node that this process runs on.
--
-- Other tasks may run on the same node, and an @mpirun@ does not know of the
-- others: if it bound its processes to cores, each would take the same ones.
-- Inside a Slurm step, @mpirun@ allows only as many processes as the step has
-- tasks, whatever @--host@ says. A worker is one task with many cores, so
-- without @--oversubscribe@ the start fails.
sdpbCommand :: NumCPUs -> ReductionSolvers -> Command
sdpbCommand numCores solvers = case solvers.mpirun of
  Just mpirun | numCores > 1 -> MkCommand
    { executable = mpirun.executable
    , arguments =
        [ "--host", "localhost:" <> processes, "--bind-to", "none", "--oversubscribe", "-n", processes
        , solvers.sdpb.executable ]
    , environmentVariables = solvers.sdpb.environmentVariables <> mpirun.environmentVariables
    }
  _ -> toCommand solvers.sdpb
  where
    processes = fromString (show numCores)

toCommand :: Program -> Command
toCommand p = MkCommand
  { executable = p.executable, arguments = [], environmentVariables = p.environmentVariables }

-- | Why a bound has no reduced program.
data NotReduced
  = -- | The equations of the dual program have no solution.
    NoBound
  | -- | The reason why the reduction is not finished.
    Unfinished Text
  | -- | A file of an outcome that cannot be read, and why.
    BadOutcomeFile OsPath String
  | -- | The SDP with this info file was made for another key. The path has the
    -- whole key, so this is a file that was put there by hand.
    WrongPolySdp OsPath
  deriving stock Show

instance Exception NotReduced where
  displayException = \case
    NoBound -> "No bound exists: the equations of the dual program have no solution."
    Unfinished why -> "The reduction is not finished: " <> Text.unpack why
    BadOutcomeFile path why ->
      "The outcome in " <> OsString.toString path <> " cannot be read: " <> why
    WrongPolySdp path ->
      "The SDP in " <> OsString.toString path <> " is not the one that the bound asks for."

-- | The solution of a bound that is built, given where its files are. It is
-- an error if the bound could not be reduced.
solveBound :: Solver -> (BoundFileKey -> OsPath) -> BoundKey -> IO Solution
solveBound solver resolve bound = do
  outcome <- readOutcome (resolve (MkBoundFileKey bound ReductionOutcome))
  case outcome of
    IsReduced        -> solve solver (resolve (MkBoundFileKey bound ReducedSdpa))
    NoBoundExists    -> throwIO NoBound
    IsUnfinished why -> throwIO (Unfinished why)

readOutcome :: OsPath -> IO Outcome
readOutcome path =
  Aeson.eitherDecodeFileStrict (OsString.toString path) >>= either (throwIO . BadOutcomeFile path) pure

-- | Removes the outcome of a bound whose reduction was not finished, so that
-- the scheduler reduces it again.
forgetUnfinished :: (BoundFileKey -> OsPath) -> BoundKey -> IO ()
forgetUnfinished resolve bound = do
  exists <- doesFileExist path
  when exists $ do
    outcome <- readOutcome path
    case outcome of
      IsUnfinished _ -> removeFile path
      IsReduced      -> pure ()
      NoBoundExists  -> pure ()
  where
    path = resolve (MkBoundFileKey bound ReductionOutcome)

-- | Reduces one bound and writes its files; adds no tasks.
instance TaskKey BoundKey where
  type TaskConfig BoundKey = ReductionSolvers
  type OutKey BoundKey = BoundFileKey
  type StatKeyOf BoundKey = BuildTask
  taskKind = CustomTask reductionTask
  toStatKey _ key = Just (BoundReduction key.polySdpKey.level)
  maxThreads _ _ _ = reductionThreads
  tag _ = Just "Reduction"
