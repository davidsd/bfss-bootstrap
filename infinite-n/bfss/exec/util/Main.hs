{-# LANGUAGE ScopedTypeVariables #-}
{-# LANGUAGE DataKinds             #-}
{-# LANGUAGE DuplicateRecordFields #-}
{-# LANGUAGE LambdaCase            #-}
{-# LANGUAGE OverloadedRecordDot   #-}
{-# LANGUAGE OverloadedStrings     #-}
{-# LANGUAGE TypeApplications      #-}

-- | A program for one's own computer: it builds one SDP or one bound without
-- Slurm, compares two SDPs, and computes the fusion matrices again. The
-- builds start it as their worker too.
module Main (main) where

import BFSS.Bound                        (ObjectiveTerm (..))
import BFSS.Build                        (PolySdpBuildConfig (..), buildBounds,
                                          buildPolySdp)
import BFSS.Bound.Solve                  (Solver (..))
import BFSS.Build.Reduction              (BoundKey (..), ReductionSolvers (..),
                                          solveBound)
import Control.Monad.Reader              (local)
import BFSS.PositivityBlocks             (eigenvalueDummyOp)
import BFSS.Level                        (Level (..))
import BFSS.PolySdp                      (PolySdpKey (..), PolySdpType (..))
import BFSS.PolySdp.Format               (PolySdpChunk (..), findPolySdpFiles,
                                          readPolySdpChunkBinary)
import BFSS.Programs.DefaultPathResolver (PathResolverWithStrategy (..))
import BFSS.Programs.Defaults            (defaultStorageStrategy,
                                          siteReductionSolvers, siteSolver)
import BFSS.Tr                           (Tr, trPP, trXX, trXXXX)
import Bootstrap.Math.FreeVect           (vec, (*^))
import Bootstrap.Math.Linear             qualified as Lin
import Control.Monad                     (forM, unless)
import Data.Map.Strict                   qualified as Map
import Data.Maybe                        (catMaybes)
import Data.Set                          qualified as Set
import Data.String                       (fromString)
import Data.Text                         qualified as Text
import Data.Text.Read                    qualified as Text
import Data.Vector                       qualified as Vector
import GHC.Conc                          (getNumProcessors)
import Hyperion                          (HyperionOpts (..), Job, JobEnv (..),
                                          ProgramId (..), ProgramInfo (..),
                                          defaultHyperionConfig,
                                          defaultHyperionStaticConfig,
                                          runHyperion, runJobLocal)
import Hyperion.OsPath                   (OsPath, (</>))
import Hyperion.Program                  (Program (..), program)
import Hyperion.Scheduler                (resolvePath)
import Hyperion.WorkerCommand            (WorkerArguments, workerOpts)
import Math.Bn.Fusion                    (writeFusionData)
import Math.Bn.Weight                    (Weight (..))
import Options.Applicative
import System.Directory.OsPath           (findExecutable)
import System.Exit                       (die, exitFailure)
import System.File.OsPath                qualified as File
import System.OsPath                     (takeFileName)

data Command
  = FusionCmd
  | PolySdpBuildCmd Level OsPath PolySdpType Bool
  | BoundBuildCmd Level OsPath PolySdpType Bool [(ObjectiveTerm, Rational)] [(Tr, Rational)] ReductionSolvers
  | ComparePolySdpsCmd OsPath OsPath
  | WorkerCmd WorkerArguments

commandParser :: Parser Command
commandParser =
  hsubparser $
    command "worker"
      (info (WorkerCmd <$> workerOpts)
             (progDesc "Run one task of a build. The build starts these itself."))
    <>
    command
      "fusion"
      (info (pure FusionCmd) (progDesc "Generate the fusion data and write it to the folder data/, which must exist. Run this in the folder of the package, then compile again"))
      <> command
           "poly-sdp-build"
           (info polySdpBuildParser (progDesc "Build a PolySdp locally"))
      <> command
           "bound-build"
           (info boundBuildParser (progDesc "Build one bound locally: the PolySdp, the exact program that minimizes the objective, its exact reduction, and the solution by SDPB"))
      <> command
           "compare-poly-sdps"
           (info comparePolySdpsParser
             (progDesc "Compare a PolySdp directory written block by block against a reference: info files byte for byte, each non-empty chunk against the reference chunk with the same label"))
  where
    comparePolySdpsParser =
      ComparePolySdpsCmd
        <$> (fromString <$> strArgument (metavar "REFERENCE_DIR"))
        <*> (fromString <$> strArgument (metavar "NEW_DIR"))
    polySdpBuildParser =
      PolySdpBuildCmd
        <$> (MkLevel <$> argument auto (metavar "LEVEL"))
        <*> buildDirParser
        <*> polySdpTypeParser
        <*> switch
              ( long "scan-trXXXX"
                <> help "Scan operators tr X^2, tr P^2, tr X^4, not tr X^2, tr P^2"
              )

    boundBuildParser =
      BoundBuildCmd
        <$> (MkLevel <$> argument auto (metavar "LEVEL"))
        <*> buildDirParser
        <*> polySdpTypeParser
        <*> switch (long "scan-trXXXX" <> help "Scan operators tr X^2, tr P^2, tr X^4, not tr X^2, tr P^2")
        <*> objectiveParser
        <*> substitutionParser
        <*> reductionSolversParser

    -- The mpirun of the configuration belongs to the SDPB of the configuration.
    reductionSolversParser = solversWith
      <$> (programOption (long "highs" <> help "The program HiGHS (default: that of the configuration)")
            <|> pure siteReductionSolvers.highs)
      <*> optional (programOption
            (long "sdpb" <> help "The program SDPB, run as one process in a reduction (default: that of the configuration, with its mpirun)"))
      where
        solversWith highs = \case
          Just sdpb -> MkReductionSolvers { highs = highs, sdpb = sdpb, mpirun = Nothing }
          Nothing   -> siteReductionSolvers { highs = highs }

    programOption :: Mod OptionFields String -> Parser Program
    programOption mods = program . fromString <$> strOption (metavar "PATH" <> mods)

    objectiveParser =
      catMaybes
        <$> sequenceA
              [ fmap ((ObjTr trXX,) <$>) . optional $
                  rationalOption
                    ( long "objective-trXX"
                      <> metavar "NUM"
                      <> help "Coefficient of trXX in the objective"
                    )
              , fmap ((ObjTr trPP,) <$>) . optional $
                  rationalOption
                    ( long "objective-trPP"
                      <> metavar "NUM"
                      <> help "Coefficient of trPP in the objective"
                    )
              , fmap ((ObjTr trXXXX,) <$>) . optional $
                  rationalOption
                    ( long "objective-trXXXX"
                      <> metavar "NUM"
                      <> help "Coefficient of trXXXX in the objective"
                    )
              , fmap ((ObjMatrixTrace,) <$>) . optional $
                  rationalOption
                    ( long "objective-matrix-trace"
                      <> metavar "NUM"
                      <> help "Coefficient of ObjMatrixTrace in the objective"
                    )
              ]

    substitutionParser =
      catMaybes
        <$> sequenceA
              [ fmap ((trXX,) <$>) . optional $
                  rationalOption
                    ( long "subst-trXX"
                      <> metavar "NUM"
                      <> help "Value to substitute for trXX"
                    )
              , fmap ((trPP,) <$>) . optional $
                  rationalOption
                    ( long "subst-trPP"
                      <> metavar "NUM"
                      <> help "Value to substitute for trPP"
                    )
              , fmap ((trXXXX,) <$>) . optional $
                  rationalOption
                    ( long "subst-trXXXX"
                      <> metavar "NUM"
                      <> help "Value to substitute for trXXXX"
                    )
              , fmap ((eigenvalueDummyOp,) <$>) . optional $
                  rationalOption
                    ( long "subst-mu"
                      <> metavar "NUM"
                      <> help "Value to substitute for the adjoint eigenvalue (the dummy operator of an adjoint gap SDP)"
                    )
              ]

buildDirParser :: Parser OsPath
buildDirParser =
  fmap fromString $
  strOption
    ( long "dir"
      <> metavar "PATH"
      <> help "The folder for everything that is built"
    )

rationalOption :: Mod OptionFields Rational -> Parser Rational
rationalOption mods =
  option (eitherReader readRational) mods
  where
    readRational s =
      case Text.rational (Text.pack s) of
        Right (x, rest)
          | Text.null rest -> Right x
          | otherwise      -> Left ("Unexpected trailing input in rational value: " <> Text.unpack rest)
        Left err ->
          Left ("Could not parse rational value: " <> err)

polySdpTypeParser :: Parser PolySdpType
polySdpTypeParser =
  AdjointGapBound <$> option (eitherReader readWeight4)
    ( long "adjoint-gap-bound"
      <> metavar "W1,W2,W3,W4"
      <> help "Build an adjoint gap bound SDP for this natural-basis weight"
    )
  <|> flag' NormPositivityFermionBound
    ( long "fermion-bound"
      <> help "Build the norm-positivity SDP with the fermion-bound localizing blocks (NormPositivityFermionBound)"
    )
  <|> pure NormPositivity

readWeight4 :: String -> Either String (Weight 4)
readWeight4 s =
  case traverse readRationalText (Text.splitOn (Text.pack ",") (Text.pack s)) of
    Right coords
      | length coords == 4 ->
          Right $ MkWeight $ Lin.fromRawVector $ Vector.fromList coords
      | otherwise ->
          Left $
            "Expected exactly four comma-separated weight coordinates, got "
              <> show (length coords)
    Left err -> Left err
  where
    readRationalText t =
      case Text.rational (Text.strip t) of
        Right (x, rest)
          | Text.null rest -> Right x
          | otherwise      -> Left ("Unexpected trailing input in weight coordinate: " <> Text.unpack rest)
        Left err ->
          Left ("Could not parse weight coordinate: " <> err)

main :: IO ()
main = do
  cmd <- execParser opts
  case cmd of
    WorkerCmd arguments ->
      runHyperion (\() -> defaultHyperionConfig ".") defaultHyperionStaticConfig (\_ _ -> pure ()) (HyperionWorker arguments)
    FusionCmd ->
      writeFusionData
    PolySdpBuildCmd level buildDir polySdpType scanX4 ->
      testBuild level buildDir polySdpType scanX4
    BoundBuildCmd level buildDir polySdpType scanX4 objective subst solvers ->
      localBoundBuild level buildDir polySdpType scanX4 objective subst solvers
    ComparePolySdpsCmd refDir newDir ->
      comparePolySdps refDir newDir
  where
    comparePolySdps :: OsPath -> OsPath -> IO ()
    comparePolySdps refDir newDir = do
      (refInfo, refChunks) <- findPolySdpFiles refDir
      (newInfo, newChunks) <- findPolySdpFiles newDir
      infoSame <- (==) <$> File.readFile' refInfo <*> File.readFile' newInfo
      jsonSame <- (==) <$> File.readFile' (refDir </> "info.json") <*> File.readFile' (newDir </> "info.json")
      -- Chunk files are named by the block's slug (its type and sector),
      -- the same in both directories, so each file is compared with its
      -- namesake; the label inside a chunk is the block's position in the
      -- SDP, not its file name. Empty chunks (trailing files) are compared
      -- too: they must agree as well.
      results <- forM newChunks $ \path -> do
        chunk :: PolySdpChunk <- readPolySdpChunkBinary path
        let refPath = refDir </> takeFileName path
        same <- (==) <$> File.readFile' refPath <*> File.readFile' path
        pure (null chunk.entries, if same then Right refPath else Left path)
      let
        matched = Set.fromList [ p | (_, Right p) <- results ]
        empties = length [ () | (True, _) <- results ]
        differing = [ p | (_, Left p) <- results ]
        unmatched = filter (`Set.notMember` matched) refChunks
      putStrLn $ "info.bin identical: " <> show infoSame
      putStrLn $ "info.json identical: " <> show jsonSame
      putStrLn $ "chunk files: " <> show (length newChunks) <> " new, of them " <> show empties <> " empty; "
        <> show (length refChunks) <> " in the reference; " <> show (Set.size matched) <> " byte-identical, "
        <> show (length differing) <> " differing, " <> show (length unmatched) <> " reference chunks without a match"
      unless (null differing) $ putStrLn $ "differing: " <> show differing
      unless (null unmatched) $ putStrLn $ "unmatched: " <> show unmatched
      unless (infoSame && jsonSame && null differing && null unmatched) exitFailure

    opts =
      info
        (commandParser <**> helper)
        (fullDesc <> progDesc "bfss utility commands")

    testBuild :: Level -> OsPath -> PolySdpType -> Bool -> IO ()
    testBuild level buildDir polySdpType scanX4 =
      runLocalBuild buildDir $
      buildPolySdp localBuildConfig Nothing (pure (localResolver buildDir)) [localPolySdpKey level polySdpType scanX4]

    localBoundBuild
      :: Level -> OsPath -> PolySdpType -> Bool
      -> [(ObjectiveTerm, Rational)] -> [(Tr, Rational)] -> ReductionSolvers -> IO ()
    localBoundBuild level buildDir polySdpType scanX4 objective subst namedSolvers = do
      highs <- findProgram namedSolvers.highs
      sdpb <- findProgram namedSolvers.sdpb
      mpirun <- traverse findProgram namedSolvers.mpirun
      let
        solvers = MkReductionSolvers { highs = highs, sdpb = sdpb, mpirun = mpirun }
        solver = siteSolver { program = solvers.sdpb }
      runLocalBuild buildDir $
        buildBounds localBuildConfig solvers Nothing (pure resolver) [bound]
      solution <- solveBound solver (resolvePath resolver) bound
      print solution
      where
        resolver = localResolver buildDir
        bound = MkBoundKey
          { polySdpKey = localPolySdpKey level polySdpType scanX4
          , objective  = foldMap (\(term, coeff) -> coeff *^ vec term) objective
          , scanValues = Map.fromList subst
          }

    -- A name without a folder is looked up in the folders of the PATH, here
    -- and not after hours of building.
    findProgram :: Program -> IO Program
    findProgram named = do
      found <- findExecutable named.executable
      case found of
        Just path -> pure named { executable = path }
        Nothing   -> die ("There is no program " <> show named.executable)

    -- The scheduler starts a worker process for each CPU of the node, and
    -- refuses a task whose minimum threads the node does not have. The
    -- largest minimum of any task is 16 ('BFSS.Build.Estimates'), so that
    -- is what a machine with fewer CPUs says it has.
    runLocalBuild :: OsPath -> Job () -> IO ()
    runLocalBuild buildDir build = do
      cpus <- max 16 <$> getNumProcessors
      runJobLocal defaultHyperionStaticConfig programInfo $
        local (\env -> env { jobNodeCpus = cpus }) build
      where
        programInfo = ProgramInfo
          { programId       = ProgramId "local"
          , programDatabase = buildDir </> "local.sqlite"
          , programLogDir   = buildDir </> "logs"
          , programDataDir  = buildDir
          }

    localBuildConfig = MkPolySdpBuildConfig
      { kinematicRelationsChunkSize = 200
      , dynamicalEquationsNumChunks = 10
      , posMatrixNumChunks          = 10
      , singletVevNumThreads        = 5
      }

    localResolver buildDir = MkPathResolverWithStrategy
      { persistentDir = buildDir
      , globalDir     = buildDir
      , localDir      = buildDir
      , storageStrategy = defaultStorageStrategy
      }

    localPolySdpKey :: Level -> PolySdpType -> Bool -> PolySdpKey
    localPolySdpKey level polySdpType scanX4 = MkPolySdpKey
      { level       = level
      , chunkSize   = 1000
      , scanOps     = if scanX4 then [trXX, trPP, trXXXX] else [trXX, trPP]
      , polySdpType = polySdpType
      }
