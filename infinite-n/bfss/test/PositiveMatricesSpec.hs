{-# LANGUAGE DuplicateRecordFields #-}
{-# LANGUAGE NoFieldSelectors      #-}
{-# LANGUAGE OverloadedRecordDot   #-}
{-# LANGUAGE OverloadedStrings     #-}

-- | The positive-matrix chunks formed shard by shard add up to the whole
-- entries: at level 7, for every block of the norm-positivity SDP, the sum
-- over the block's chunks of 'chunkEntries' (each computed with the whole
-- solutions, which contain every shard) equals the entries computed
-- directly, and every pair of the upper triangle is covered. The program
-- for a bound made from the entries is compared with a stored one, which
-- would show a changed sign or a lost row.
module PositiveMatricesSpec (tests) where

import BFSS.Bound                  (ObjectiveTerm (..))
import BFSS.Bound.Problem          (boundProblem)
import BFSS.Build.PositiveMatrices (ChunkedMatrixInfo (..),
                                    PositiveMatricesKey (..),
                                    chunkEntries,
                                    positiveMatrixChunkKeyMap)
import BFSS.ChargeConjugation      (positivitySectorBases)
import BFSS.DynamicalSolution      (solveDynamicalEquationsUpToLevel)
import BFSS.InnerProduct           (opExprInnerProduct)
import BFSS.KinematicSolution      (kinematicSolutionLevel)
import BFSS.Level                  (Level (..))
import BFSS.PolySdp                (PolySdpKey (..), PolySdpType (..),
                                    PositiveMatrixType (..))
import BFSS.PolySdp.Assembly       (blockEntries, blockPosition,
                                    polySdpInfoOf, summarizeBlock)
import BFSS.PolySdp.Format         (PolySdpChunk (..))
import BFSS.Tr                     (trPP, trXX)
import Bootstrap.Math.FreeVect     (vec)
import Control.Monad               (forM_)
import Data.ByteString.Char8       qualified as ByteString
import Data.Map.Strict             qualified as Map
import Data.Matrix                 qualified as Matrix
import Data.Set                    qualified as Set
import ExactFR                     (writeProblem)
import Hyperion.OsPath             ((</>))
import Hyperion.OsString           (fromString, toString)
import Math.SparseSymmetricMatrix  qualified as SparseSymmetric
import SparseRREF.SparseMatrix     (defaultRrefOptions)
import System.IO.Temp              (withSystemTempDirectory)
import Test.Tasty                  (TestTree, testGroup)
import Test.Tasty.HUnit            (assertEqual, assertFailure, testCase)

tests :: TestTree
tests = testGroup "PositiveMatrices"
  [ testCase "the chunks of every level-7 block add up to the directly computed entries and cover every pair" $ do
      let level = MkLevel 7
          scanOps = [trXX, trPP]
          kinematicSolution = kinematicSolutionLevel 7
          dynamicalSolution = solveDynamicalEquationsUpToLevel defaultRrefOptions 7 scanOps
          key = MkPositiveMatricesKey { level = level, scanOps = scanOps, polySdpType = NormPositivity, approxNumChunks = 20 }
      forM_ (Map.toList (positiveMatrixChunkKeyMap key)) $ \(matType, info) -> do
        let summed = Map.unionsWith (+) (map (chunkEntries kinematicSolution dynamicalSolution) info.chunkKeys)
            basis = case matType of
              InnerProductMatrix weight parity -> positivitySectorBases level Map.! weight Map.! parity
              _ -> error "not a block of a norm-positivity SDP"
            n = length basis
            pairs = [ (i, j) | i <- [1 .. n], j <- [i .. n] ]
            direct = Map.fromList [ ((i, j), opExprInnerProduct kinematicSolution dynamicalSolution (basis !! (i - 1)) (basis !! (j - 1))) | (i, j) <- pairs ]
        assertEqual (show matType <> ": pairs covered") (Set.fromList pairs) (Map.keysSet summed)
        assertEqual (show matType <> ": entries") direct summed

  , testCase "the level-7 program at tr X^2 = 8 is the stored one, line by line" $ do
      -- test/level-7.qsdp minimizes tr P^2. bfss-util bound-build wrote it.
      -- An older one, without one row that depends on others, had blocks
      -- that agreed with those of a separate version. The exact reduction
      -- of the two is the same file.
      let level = MkLevel 7
          scanOps = [trXX, trPP]
          kinematicSolution = kinematicSolutionLevel 7
          dynamicalSolution = solveDynamicalEquationsUpToLevel defaultRrefOptions 7 scanOps
          sdpKey = MkPolySdpKey { level = level, chunkSize = 1000, scanOps = scanOps, polySdpType = NormPositivity }
          finished basis =
            SparseSymmetric.fromMatrix
              (Matrix.fromLists [ [ opExprInnerProduct kinematicSolution dynamicalSolution v w | w <- basis ] | v <- basis ])
          blocks = Map.fromList
            [ (InnerProductMatrix weight parity, finished basis)
            | (weight, sectors) <- Map.toList (positivitySectorBases level)
            , (parity, basis) <- Map.toList sectors
            , not (null basis) ]
          info = polySdpInfoOf sdpKey (Map.map summarizeBlock blocks)
          chunk = MkPolySdpChunk
            { label = "all"
            , entries = concat
                [ blockEntries info (blockPosition info matType) block
                | (matType, block) <- Map.toList blocks ]
            }
      problem <- either (assertFailure . show) pure $
        boundProblem (vec (ObjTr trPP)) (Map.fromList [(trXX, 8)]) info [chunk]
      withSystemTempDirectory "level-7" $ \folder -> do
        let path = fromString folder </> "program.qsdp"
        writeProblem path problem
        expected <- ByteString.readFile "test/level-7.qsdp"
        written <- ByteString.readFile (toString path)
        assertEqual "the lines" (ByteString.lines expected) (ByteString.lines written)
  ]
