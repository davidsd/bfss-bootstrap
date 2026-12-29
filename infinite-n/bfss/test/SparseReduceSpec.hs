module SparseReduceSpec
  ( tests
  ) where

import Bootstrap.Math.FreeVect qualified as FreeVect
import Control.Monad           (forM_)
import Data.Map.Strict         qualified as Map
import Data.Set                qualified as Set
import Math.SparseReduce
import SparseRREF.SparseMatrix (defaultRrefOptions)
import Test.Tasty              (TestTree, testGroup)
import Test.Tasty.HUnit        (assertEqual, testCase)

substituteSolution
  :: Ord b
  => Map.Map b (FreeVect.FreeVect b Rational)
  -> FreeVect.FreeVect b Rational
  -> FreeVect.FreeVect b Rational
substituteSolution solutions =
  FreeVect.evalFreeVect $ \b ->
    Map.findWithDefault (FreeVect.vec b) b solutions

tests :: TestTree
tests =
  testGroup
    "SparseReduce"
    [ testCase "empty system" $ do
        assertEqual
          "expected no solutions"
          Map.empty
          (sparseReduce defaultRrefOptions compare (const True) ([] :: [FreeVect.FreeVect Int Rational]))
    , testCase "single equation is satisfied by returned solution" $ do
        let equations =
              [ FreeVect.fromList
                  [ (0 :: Int, 1)
                  , (1, 2)
                  ]
              ]
            solutions = sparseReduce defaultRrefOptions compare (const True) equations
        assertEqual "expected one pivot variable" [0] (Map.keys solutions)
        mapM_
          (\equation ->
            assertEqual
              "substituting the solution should satisfy the equation"
              0
              (substituteSolution solutions equation))
          equations
    , testCase "two equations reduce consistently" $ do
        let equations =
              [ FreeVect.fromList
                  [ (0 :: Int, 1)
                  , (1, 2)
                  , (2, (-1))
                  ]
              , FreeVect.fromList
                  [ (1 :: Int, 1)
                  , (2, (-3))
                  ]
              ]
            solutions = sparseReduce defaultRrefOptions compare (const True) equations
        assertEqual "expected the first two variables to be solved" [0, 1] (Map.keys solutions)
        mapM_
          (\equation ->
            assertEqual
              "substituting the solutions should satisfy the equations"
              0
              (substituteSolution solutions equation))
          equations
    , testCase "equations delivered one at a time give the list solution, with terms that may not be solved for" $ do
        let equations =
              [ FreeVect.fromList [ (0 :: Int, 1), (1, 2), (2, -1), (4, 3) ]
              , FreeVect.fromList [ (1, 1), (2, -3), (3, 5) ]
              , FreeVect.fromList [ (0, 2), (3, 1), (4, -7) ]
              , FreeVect.fromList [ (2, 4), (4, 1) ]
              ]
            -- Variables 3 and 4 may not be pivots. The system has rank 4
            -- with three variables allowed as pivots, so the reduction
            -- leaves a relation between variables 3 and 4 that no pivot
            -- value can satisfy; the point is that the two ways of
            -- solving agree.
            maySolveFor v = v < 3
            opts = defaultRrefOptions
            fromList = sparseReduce opts compare maySolveFor equations
            terms = Set.unions (map (Map.keysSet . FreeVect.toMap) equations)
        delivered <-
          sparseReduceRows opts compare maySolveFor terms (length equations) (forM_ equations) $ \solved -> do
            values <- mapM (\(term, readValue) -> do value <- readValue; pure (term, value)) solved
            pure (Map.fromList values)
        assertEqual "the same solution" fromList delivered
        assertEqual "the three allowed variables solved" [0, 1, 2] (Map.keys delivered)
    ]
