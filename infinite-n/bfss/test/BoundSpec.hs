{-# LANGUAGE LambdaCase          #-}
{-# LANGUAGE NoFieldSelectors    #-}
{-# LANGUAGE OverloadedRecordDot #-}
{-# LANGUAGE OverloadedStrings   #-}

module BoundSpec
  ( tests
  ) where

import BFSS.Bound                (ObjectiveTerm (..))
import BFSS.Bound.Problem        (BoundProblemError (..), boundProblem)
import BFSS.Bound.Solve          (Solution (..), SolveError (..), readReport,
                                  writeSdpa)
import BFSS.Build.Reduction      (BadBound (..), BoundKey (..), Outcome (..),
                                  checkBound, forgetUnfinished, reduceBound)
import BFSS.Level                (Level (..))
import BFSS.PolySdp              (CParity (..), PolySdpKey (..),
                                  PolySdpType (..), PositiveMatrixType (..))
import BFSS.PolySdp.Format       (PolySdpChunk (..), PolySdpInfo (..),
                                  listToIndexMap)
import BFSS.Tr                   (MultiTr, Tr, fromSingleTr, multiTrToTermList,
                                  trPP, trXX, trXXXX)
import Bootstrap.Math.FreeVect   (FreeVect, vec, (*^))
import Bootstrap.Math.Linear     qualified as Linear
import Control.Exception         (try)
import Data.IntMap.Strict        qualified as IntMap
import Data.List                 (partition, sort)
import Data.Map.Strict           (Map)
import Data.Map.Strict           qualified as Map
import Data.Ratio                ((%))
import Data.Set                  qualified as Set
import Data.Text                 (Text)
import Data.Text                 qualified as Text
import Data.Vector               qualified as Vector
import ExactFR                   (Command (..), Entry (..), Problem,
                                  ReductionFailure (..), Solvers (..),
                                  constantMatrix,
                                  mkBlock, mkProblem, objectiveCoefficients,
                                  objectiveConstant, problemBlocks,
                                  variableMatrices, variableNames)
import Hyperion.OsPath           (OsPath, (</>))
import Hyperion.OsString         (fromString, toString)
import Hyperion.Util.EncodeFile  (encodeJsonFileAtomic)
import Math.Bn.Weight            (Weight (..))
import System.Directory.OsPath   (doesFileExist)
import System.IO.Temp            (withSystemTempDirectory)
import Test.Tasty                (TestTree, testGroup)
import Test.Tasty.HUnit          (assertBool, assertEqual, assertFailure,
                                  testCase)

-- | minimize 3/2 x_1 such that ((1, x_1), (x_1, 1/3 + 2 x_2)) is positive.
example :: Problem
example = either (error . show) id $ do
  block <- mkBlock "block" (Vector.fromList ["1", "2"])
    [MkEntry 0 0 1, MkEntry 1 1 (1 % 3)]
    (IntMap.fromList [(0, [MkEntry 0 1 1]), (1, [MkEntry 1 1 2])])
  mkProblem (Vector.fromList ["x_1", "x_2"]) 0 (IntMap.fromList [(0, 3 % 2)]) (Vector.fromList [block])

-- | The rows of a file for SDPB, every number as a fraction.
rows :: String -> [[Rational]]
rows = map (map number . words) . lines
  where
    number text = case break (== 'e') text of
      (digits, 'e' : power) -> fromInteger (read digits) * 10 ^^ (read power :: Int)
      (digits, _)           -> fromInteger (read digits)

-- | Two blocks whose entries have tr X^2, tr P^2, tr X^4 and their products
-- in pairs, with numbers of no particular structure.
polySdpWithProducts :: (PolySdpInfo, [PolySdpChunk], [((Int, Int, Int), [(MultiTr, Rational)])])
polySdpWithProducts = (info, [ MkPolySdpChunk { label = "all", entries = map numbered entries } ], entries)
  where
    singles = map fromSingleTr [trXX, trPP, trXXXX]
    terms = Set.toAscList (Set.fromList (mempty : singles <> [ a <> b | a <- singles, b <- singles ]))
    entries =
      [ (position, [ (term, number (7 * k + i)) | (i, term) <- zip [0 :: Int ..] terms ])
      | (k, position) <- zip [1 ..] [(1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 1, 1)] ]
    number n = toRational ((n * n + 3 * n) `mod` 19 - 9) / toRational (n `mod` 4 + 1)
    numbered (position, polynomial) =
      (position, sum [ c *^ vec (listToIndexMap terms Map.! term) | (term, c) <- polynomial ])
    info = MkPolySdpInfo
      { key = exampleKey, blockSizes = [2, 1], terms = terms
      , blockTypes = [ InnerProductMatrix (MkWeight (Linear.fromRawVector (Vector.replicate 4 0))) parity | parity <- [Even, Odd] ] }

-- | A block of an SDP at the values of its terms, without its zeros and
-- counted from 0.
blockAt :: (MultiTr -> Rational) -> [((Int, Int, Int), [(MultiTr, Rational)])] -> Int -> Map (Int, Int) Rational
blockAt valueOf entries block = Map.filter (/= 0) $ Map.fromList
  [ ((i - 1, j - 1), sum [ c * valueOf term | (term, c) <- polynomial ])
  | ((b, i, j), polynomial) <- entries, b == block ]

-- | The products of the entries of a vector in pairs.
productsOf :: [Rational] -> Map (Int, Int) Rational
productsOf vector = Map.fromList
  [ ((i, j), v * w) | (i, v) <- zip [0 ..] vector, (j, w) <- zip [0 ..] vector, i <= j ]

-- | The matrices of a problem at the values of its variables, without their
-- zeros.
matricesAt :: [Rational] -> Problem -> [Map (Int, Int) Rational]
matricesAt point problem = map at (Vector.toList (problemBlocks problem))
  where
    at block = Map.filter (/= 0) $ Map.fromListWith (+) $
      [ ((i, j), c) | MkEntry i j c <- constantMatrix block ] <>
      [ ((i, j), c * point !! k) | (k, matrix) <- IntMap.toList (variableMatrices block), MkEntry i j c <- matrix ]

-- | A 2 by 2 block with 1 + 2 tr X^2 and 1 on the diagonal, and 5 tr P^2 next to it.
polySdp :: (PolySdpInfo, [PolySdpChunk])
polySdp =
  ( MkPolySdpInfo
      { key = exampleKey
      , blockSizes = [2]
      , blockTypes = [InnerProductMatrix (MkWeight (Linear.fromRawVector (Vector.replicate 4 0))) Even]
      , terms = terms
      }
  , [ MkPolySdpChunk
        { label = "block_1_chunk_1"
        , entries =
            [ ((1, 1, 1), vec (index mempty) + 2 *^ vec (index (fromSingleTr trXX)))
            , ((1, 1, 2), 5 *^ vec (index (fromSingleTr trPP)))
            , ((1, 2, 2), vec (index mempty))
            ]
        }
    ]
  )
  where
    terms = sort [mempty, fromSingleTr trXX, fromSingleTr trPP]
    index term = listToIndexMap terms Map.! term

exampleKey :: PolySdpKey
exampleKey = MkPolySdpKey
  { level = MkLevel 5, chunkSize = 1000, scanOps = [trXX, trPP], polySdpType = NormPositivity }

boundKey :: FreeVect ObjectiveTerm Rational -> BoundKey
boundKey objective =
  MkBoundKey { polySdpKey = exampleKey, objective = objective, scanValues = Map.fromList [(trXX, 8)] }

report :: Text -> Text
report reason = Text.unlines
  [ "terminateReason = " <> reason <> ";"
  , "primalObjective = -0.25;"
  , "dualObjective   = -0.125;"
  , "dualityGap      = 1e-17;"
  , "primalError     = 2e-40;"
  , "dualError       = 3e-50;"
  ]

optimal :: Text
optimal = "\"found primal-dual optimal solution\""

tests :: TestTree
tests =
  testGroup
    "Bound"
    [ testCase "the file for SDPB has minus the constant matrix, and counts from 1" $
        withSystemTempDirectory "bound" $ \folder -> do
          let path = fromString folder </> "example.dat-s"
          writeSdpa path example
          written <- rows <$> readFile (toString path)
          let expected =
                [ [2], [1], [2], [3 % 2, 0]
                , [0, 1, 1, 1, -1], [0, 1, 2, 2, -1 % 3], [1, 1, 1, 2, 1], [2, 1, 2, 2, 2] ]
          assertEqual "the length of each row" (map length expected) (map length written)
          assertBool "every number, to 768 bits" $
            and (zipWith (\x y -> abs (x - y) <= abs x / 2 ^ (768 :: Int)) (concat expected) (concat written))
    , testCase "a value for tr X^2 goes to the constant matrix" $ do
        let (info, chunks) = polySdp
        problem <- either (assertFailure . show) pure $
          boundProblem (3 *^ vec (ObjTr trPP)) (Map.fromList [(trXX, 3)]) info chunks
        assertEqual "the objective" (IntMap.fromList [(0, 3)]) (objectiveCoefficients problem)
        assertEqual "the constant matrix" [[MkEntry 0 0 7, MkEntry 1 1 1]]
          (map constantMatrix (Vector.toList (problemBlocks problem)))
        assertEqual "the matrix of tr P^2" [IntMap.fromList [(0, [MkEntry 0 1 5])]]
          (map variableMatrices (Vector.toList (problemBlocks problem)))
    , testCase "at the expectation values of a state, the program has the values of the SDP" $ do
        let (info, chunks, entries) = polySdpWithProducts
            value tr = Map.fromList [(trXX, 45 % 7), (trPP, -11 % 7), (trXXXX, 13 % 5)] Map.! tr
            valueOf term = product (map value (multiTrToTermList term))
            byName = Map.fromList [ (Text.pack (show term), valueOf term) | term <- info.terms ]
        problem <- either (assertFailure . show) pure $
          boundProblem (5 *^ vec (ObjTr trPP) - (7 % 3) *^ vec (ObjTr trXXXX)) (Map.fromList [(trXX, value trXX)]) info chunks
        let point = map (byName Map.!) (Vector.toList (variableNames problem))
        assertEqual "the matrices, and that of the products last"
          [blockAt valueOf entries 1, blockAt valueOf entries 2, productsOf (1 : map value (sort [trPP, trXXXX]))]
          (matricesAt point problem)
        assertEqual "the objective" (5 * value trPP - (7 % 3) * value trXXXX)
          (objectiveConstant problem + sum [ c * point !! k | (k, c) <- IntMap.toList (objectiveCoefficients problem) ])
    , testCase "with values for tr X^2 and tr P^2, the products with them have the true values" $ do
        let (info, chunks, entries) = polySdpWithProducts
            value tr = Map.fromList [(trXX, 45 % 7), (trPP, -11 % 7), (trXXXX, 13 % 5)] Map.! tr
            valueOf term = product (map value (multiTrToTermList term))
            point = Map.fromList
              [ (Text.pack (show (fromSingleTr trXXXX)), value trXXXX)
              , (Text.pack (show (fromSingleTr trXXXX <> fromSingleTr trXXXX)), value trXXXX ^ (2 :: Int)) ]
        problem <- either (assertFailure . show) pure $
          boundProblem (vec (ObjTr trXXXX)) (Map.fromList [ (tr, value tr) | tr <- [trXX, trPP] ]) info chunks
        assertEqual "the variables" (Map.keys point) (sort (Vector.toList (variableNames problem)))
        assertEqual "the matrices, and that of the square of tr X^4 last"
          [blockAt valueOf entries 1, blockAt valueOf entries 2, productsOf [1, value trXXXX]]
          (matricesAt (map (point Map.!) (Vector.toList (variableNames problem))) problem)
    , testCase "an SDP whose first term is not the identity is an error" $ do
        let (info, chunks) = polySdp
        case boundProblem (vec (ObjTr trPP)) Map.empty info { terms = drop 1 info.terms } chunks of
          Left NoIdentity -> pure ()
          other -> assertFailure (either show (const "a problem") other)
    , testCase "an objective that is not a variable is an error" $ do
        let (info, chunks) = polySdp
        case boundProblem (vec (ObjTr trXXXX)) (Map.fromList [(trXX, 3)]) info chunks of
          Left (ObjectiveNotAVariable tr) -> assertEqual "the operator" trXXXX tr
          other -> assertFailure (either show (const "a problem") other)
    , testCase "an objective with nothing to minimize is refused" $ do
        let refused objective = either describe (const "accepted") (checkBound (boundKey objective))
        assertEqual "none" "empty" (refused mempty)
        assertEqual "tr X^2, which has a value" ("has value " <> show (trXX :: Tr)) (refused (vec (ObjTr trXX)))
        assertEqual "tr P^2" "accepted" (refused (vec (ObjTr trPP)))
        assertEqual "a value for tr X^4, which is no scan operator" ("no scan operator " <> show trXXXX) $
          either describe (const "accepted") $
          checkBound (boundKey (vec (ObjTr trPP))) { scanValues = Map.fromList [(trXXXX, 1)] }
    , testCase "only an unfinished reduction is tried again" $
        withSystemTempDirectory "outcome" $ \folder -> do
          let path = fromString folder </> "outcome.json"
              isKept outcome = do
                encodeJsonFileAtomic path outcome
                forgetUnfinished (const path) (boundKey (vec (ObjTr trPP)))
                doesFileExist path
          assertEqual "reduced" True =<< isKept IsReduced
          assertEqual "no bound" True =<< isKept NoBoundExists
          assertEqual "unfinished" False =<< isKept (IsUnfinished "SDPB found no solution")
    , testCase "an SDPB that does not work is an error, and one that finds no solution is an outcome" $
        withSystemTempDirectory "reduction" $ \folder -> do
          let outcomeWith :: OsPath -> Command -> IO (Either ReductionFailure (), Bool)
              outcomeWith name sdpb = do
                let boundFolder = fromString folder </> name
                result <- try $ reduceBound MkSolvers { highs = highsWithoutAnswer, sdpb = sdpb }
                  boundFolder (boundKey (vec (ObjTr trPP))) example
                written <- doesFileExist (boundFolder </> "outcome.json")
                pure (result, written)
          outcomeWith "broken" (shell "echo no such machine; exit 1") >>= \case
            (Left (SdpbFailed why _), written) -> do
              assertBool (Text.unpack why) ("no such machine" `Text.isInfixOf` why)
              assertEqual "an outcome is written" False written
            (result, _) -> assertFailure (show result)
          outcomeWith "no-solution" (shell "echo 'caught error message:'; echo 'not numerically HPD'; exit 1") >>= \case
            (Right (), written) -> assertEqual "an outcome is written" True written
            (result, _) -> assertFailure (show result)
    , testCase "SDPB's report of an optimal solution" $
        case readReport (report optimal) of
          Right solution -> assertEqual "the numbers" [-0.25, -0.125, 1e-17, 2e-40, 3e-50]
            [ solution.primalObjective, solution.dualObjective, solution.dualityGap
            , solution.primalError, solution.dualError ]
          Left e -> assertFailure (show e)
    , testCase "SDPB's report of another end gives the reason" $
        case readReport (report "\"maxComplementarity exceeded\"") of
          Left (NotOptimal reason) -> assertEqual "the reason" "\"maxComplementarity exceeded\"" reason
          other -> assertFailure (show other)
    , testCase "SDPB's report of a program without a solution" $ do
        -- With the numbers of a K that is excluded at level 11.
        let growing dualError = Text.unlines
              [ "terminateReason = \"maxComplementarity exceeded\";"
              , "primalObjective = 0.436;"
              , "dualObjective   = 1.01e54;"
              , "dualityGap      = 1;"
              , "primalError     = 34.9;"
              , "dualError       = " <> dualError <> ";" ]
        case readReport (growing "2.93") of
          Left NoSolution -> pure ()
          other           -> assertFailure (show other)
        -- With a dual error of this size the matrix Y proves nothing.
        case readReport (growing "1e40") of
          Left (NotOptimal _) -> pure ()
          other               -> assertFailure (show other)
    , testCase "a report without a number is an error" $
        case readReport (Text.unlines (filter (not . Text.isPrefixOf "dualError") (Text.lines (report optimal)))) of
          Left (BadReport _) -> pure ()
          other -> assertFailure (show other)
    ]
  where
    -- HiGHS is given the name of the solution's file as the fourth argument.
    highsWithoutAnswer = shell "echo > \"$4\""
    shell script = MkCommand
      { executable = "sh", arguments = ["-c", script, "solver"], environmentVariables = Map.empty }
    describe EmptyObjective         = "empty"
    describe (ObjectiveHasValue tr) = "has value " <> show tr
    describe (ValueOfNoScanOperator tr) = "no scan operator " <> show tr
