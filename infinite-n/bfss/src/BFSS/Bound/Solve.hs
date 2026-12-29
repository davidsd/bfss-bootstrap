{-# LANGUAGE DeriveAnyClass      #-}
{-# LANGUAGE DerivingStrategies  #-}
{-# LANGUAGE LambdaCase          #-}
{-# LANGUAGE NoFieldSelectors    #-}
{-# LANGUAGE OverloadedRecordDot #-}
{-# LANGUAGE OverloadedStrings   #-}
{-# LANGUAGE StrictData          #-}

-- | Solving a semidefinite program with SDPB. The program is
--
-- > minimize  sum_k c_k x_k
-- > such that  F_0 + sum_k x_k F_k is positive semidefinite.
--
-- It is written in the sparse format of SDPA (@.dat-s@), which SDPB reads.
module BFSS.Bound.Solve
  ( writeSdpa
  , Solver (..)
  , Solution (..)
  , solve
  , SolveError (..)
    -- * For tests
  , readReport
  ) where

import Control.Exception       (Exception (..), throwIO, try)
import Control.Monad           (unless, when)
import Data.Aeson              (FromJSON, ToJSON)
import Data.Aeson              qualified as Aeson
import Data.Binary             (Binary)
import Data.ByteString.Builder (Builder)
import Data.ByteString.Builder qualified as Builder
import Data.IntMap.Strict      qualified as IntMap
import Data.Map.Strict         qualified as Map
import Data.Scientific         (Scientific)
import Data.Text               (Text)
import Data.Text               qualified as Text
import Data.Text.Encoding      qualified as Encoding
import Data.Vector             qualified as Vector
import ExactFR                 (Block, Entry (..), Problem, constantMatrix,
                                objectiveCoefficients, objectiveConstant,
                                problemBlocks, rowLabels, variableMatrices,
                                variableNames)
import GHC.Generics            (Generic)
import Hyperion.OsPath         (OsPath, takeDirectory, (<.>), (</>))
import Hyperion.OsString       (OsString, showOs, toString)
import Hyperion.Program        (Program, ProgramError)
import Hyperion.Program        qualified as Program
import Hyperion.Util.EncodeFile (encodeJsonFileAtomic)
import Hyperion.Util.ToPath    (hashBasePath)
import System.Directory.OsPath (createDirectoryIfMissing, doesFileExist,
                                removeFile)
import System.File.OsPath      qualified as File
import Text.Read               (readMaybe)

-- | The number of bits SDPB computes with.
precision :: Int
precision = 768

---------- The program ----------

-- | Writes a program for SDPB, with every number rounded to a little more
-- than SDPB's precision. SDPA subtracts its constant matrix from the sum
-- over k, so that matrix is -F_0. The format has no place for a constant in
-- the objective, so the program must not have one.
writeSdpa :: OsPath -> Problem -> IO ()
writeSdpa path problem = do
  unless (objectiveConstant problem == 0) $
    throwIO ObjectiveHasConstant
  File.writeFile path (Builder.toLazyByteString (sdpaText problem))

sdpaText :: Problem -> Builder
sdpaText problem = mconcat
  [ line [Builder.intDec numVariables]
  , line [Builder.intDec (length blocks)]
  , line [ Builder.intDec (length (rowLabels block)) | block <- blocks ]
  , line [ decimal (IntMap.findWithDefault 0 k (objectiveCoefficients problem)) | k <- [0 .. numVariables - 1] ]
  , mconcat (zipWith blockText [1 ..] blocks)
  ]
  where
    numVariables = length (variableNames problem)
    blocks = Vector.toList (problemBlocks problem)

-- | The lines of a block with the given number: which matrix (0 is the
-- constant one), the block, the row, the column and the entry, all counted
-- from 1.
blockText :: Int -> Block -> Builder
blockText number block = mconcat
  [ matrixText 0 [ MkEntry i j (negate value) | MkEntry i j value <- constantMatrix block ]
  , mconcat [ matrixText (k + 1) entries | (k, entries) <- IntMap.toList (variableMatrices block) ]
  ]
  where
    matrixText matrix entries = mconcat
      [ line [ Builder.intDec matrix, Builder.intDec number, Builder.intDec (i + 1), Builder.intDec (j + 1), decimal value ]
      | MkEntry i j value <- entries ]

line :: [Builder] -> Builder
line fields = mconcat [ field <> " " | field <- fields ] <> "\n"

-- | A fraction in the form 1234e-5.
decimal :: Rational -> Builder
decimal value
  | value == 0 = "0"
  | otherwise  = Builder.integerDec (round (value * 10 ^^ shift)) <> "e" <> Builder.intDec (negate shift)
  where
    -- The digits before the decimal point, up to one.
    size = digits (truncate (abs value)) - digits (truncate (1 / abs value))
    shift = significantDigits - size
    digits n = if n == (0 :: Integer) then 0 else length (show n)

    significantDigits = ceiling (fromIntegral precision * logBase 10 2 :: Double) + 10

---------- SDPB ----------

-- | How to start SDPB: a program, and the arguments that come before those
-- of the solve. To run it with @mpirun@ on a GPU, the program is @mpirun@ and
-- the arguments are @-n 1 sdpb --gpu@.
data Solver = MkSolver
  { program   :: Program
  , arguments :: [OsString]
  }
  deriving stock (Eq, Ord, Show, Generic)
  deriving anyclass (Binary, ToJSON, FromJSON)

-- | An optimal solution, as SDPB reports it. The two objectives are the
-- values that SDPB found for the program and for its dual. They agree up
-- to the duality gap.
data Solution = MkSolution
  { primalObjective :: Scientific
  , dualObjective   :: Scientific
  , dualityGap      :: Scientific
  , primalError     :: Scientific
  , dualError       :: Scientific
  }
  deriving stock (Eq, Show, Generic)
  deriving anyclass (Binary, ToJSON, FromJSON)

-- | Why 'solve' returns no solution.
data SolveError
  = -- | The format of SDPA cannot express it.
    ObjectiveHasConstant
  | -- | The program has no solution, as SDPB's report shows.
    NoSolution
  | -- | The reason that SDPB gives for its end.
    NotOptimal Text
  | -- | What is wrong with SDPB's report.
    BadReport Text
  | -- | A solution file that cannot be read, and why.
    BadSolutionFile OsPath String
  deriving stock Show

instance Exception SolveError where
  displayException = \case
    ObjectiveHasConstant     -> "The objective has a constant, which SDPA's format cannot express."
    NoSolution               -> "The program has no solution."
    NotOptimal reason        -> "SDPB found no optimal solution. It ended with " <> Text.unpack reason
    BadReport problem        -> "SDPB's report: " <> Text.unpack problem
    BadSolutionFile path why -> "The solution in " <> toString path <> " cannot be read: " <> why

-- | Solves the program in a file written by 'writeSdpa', or returns its
-- solution if it was solved before. SDPB's files and the solution go to a
-- subfolder of the file's folder. Its name depends on the program and on
-- SDPB's options, so that no solution or checkpoint is used for another
-- program. A solve that was interrupted continues from the last checkpoint.
-- Any end but an optimal solution is an error.
solve :: Solver -> OsPath -> IO Solution
solve solver problemFile = do
  problem <- File.readFile' problemFile
  let
    solveFolder = takeDirectory problemFile </> hashBasePath "solve" (problem, options)
    solutionFile = solveFolder </> "solution" <.> "json"
    reportFile = solveFolder </> "out" </> "out.txt"
  solved <- doesFileExist solutionFile
  if solved
    then Aeson.eitherDecodeFileStrict (toString solutionFile) >>= either (throwIO . BadSolutionFile solutionFile) pure
    else do
      createDirectoryIfMissing True solveFolder
      -- The report has to be the one of this run.
      doesFileExist reportFile >>= flip when (removeFile reportFile)
      end <- try $ Program.run $ Program.command solver.program $ options <>
        [ "-s", problemFile
        , "--outDir", solveFolder </> "out"
        , "--checkpointDir", solveFolder </> "checkpoint"
        ]
      reported <- doesFileExist reportFile
      unless reported $
        either (throwIO @ProgramError) (\_ -> throwIO (BadReport "it is missing")) end
      -- Some versions of SDPB also fail when they find no optimal solution.
      -- The report then says why.
      report <- Encoding.decodeUtf8 <$> File.readFile' reportFile
      solution <- either throwIO pure (readReport report)
      either throwIO pure end
      encodeJsonFileAtomic solutionFile solution
      pure solution
  where
    options = solver.arguments <>
      [ "--noFinalCheckpoint"
      , "--writeSolution", "x,Y"
      , "--precision", showOs precision
      , "--maxIterations", "1000"
      , "--dualityGapThreshold", "1e-16"
      , "--primalErrorThreshold", "1e-30"
      , "--dualErrorThreshold", "1e-30"
      , "--initialMatrixScalePrimal", "1e4"
      , "--initialMatrixScaleDual", "1e4"
      , "--maxComplementarity", "1e50"
      ]

-- | Reads SDPB's @out.txt@, which has lines of the form @name = value;@.
--
-- If the program has no solution, the dual objective grows without bound,
-- and SDPB stops with \"maxComplementarity exceeded\". SDPB's dual matrix Y is
-- positive, with tr(F_k Y) = c_k up to the dual error and with -tr(F_0 Y) the dual
-- objective. Divided by the dual objective, it is a positive matrix with
-- tr(F_k Y) = 0 and tr(F_0 Y) = -1, up to errors that are here at most 1e-30.
-- Then no x makes F_0 + sum_k x_k F_k positive, because its trace with Y would
-- be -1, unless some x_k are as large as 1e30.
readReport :: Text -> Either SolveError Solution
readReport report = do
  reason <- field "terminateReason"
  when (reason == "\"maxComplementarity exceeded\"") $ do
    dualObjective <- number "dualObjective"
    dualError <- number "dualError"
    when (max 1 dualError <= 1e-30 * (dualObjective :: Scientific)) $
      Left NoSolution
  unless (reason == "\"found primal-dual optimal solution\"") $
    Left (NotOptimal reason)
  MkSolution
    <$> number "primalObjective"
    <*> number "dualObjective"
    <*> number "dualityGap"
    <*> number "primalError"
    <*> number "dualError"
  where
    fields = Map.fromList
      [ (Text.strip name, Text.strip (Text.dropWhileEnd (== ';') (Text.strip (Text.drop 1 value))))
      | (name, value) <- map (Text.breakOn "=") (Text.lines report) ]
    field name = maybe (Left (BadReport ("it has no " <> name))) Right (Map.lookup name fields)
    number name = do
      text <- field name
      maybe (Left (BadReport ("it has " <> text <> " as " <> name))) Right (readMaybe (Text.unpack text))
