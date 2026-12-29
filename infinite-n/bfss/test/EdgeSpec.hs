{-# LANGUAGE DuplicateRecordFields #-}
{-# LANGUAGE NoFieldSelectors      #-}
{-# LANGUAGE OverloadedRecordDot   #-}
{-# LANGUAGE OverloadedStrings     #-}

module EdgeSpec
  ( tests
  ) where

import BFSS.Bound            (ObjectiveTerm (..))
import BFSS.Bound.Edge       (Bracket (..), Edge (..), Interval (..),
                              Point (..), Side (..), findEdges)
import BFSS.Bound.Solve      (Solution (..))
import BFSS.Build.Reduction  (BoundKey (..), checkBound)
import BFSS.Programs.BoundJobs (Unsolved (..))
import BFSS.Programs.Bounds  (boundsOnK, isAllowed, pointKey)
import BFSS.Tr               qualified as Tr
import Bootstrap.Math.FreeVect (vec)
import Control.Monad.State   (modify, runState)
import Data.Either           (isLeft)
import Data.Map.Strict       (Map)
import Data.Map.Strict       qualified as Map
import Data.Ratio            (denominator, (%))
import Data.Text             (Text)
import Test.Tasty            (TestTree, testGroup)
import Test.Tasty.HUnit      (assertBool, assertEqual, testCase)

width :: Rational
width = 1 % 100000

-- | The brackets that are found, and the points of each step.
run :: (Point -> Either Text Bool) -> Map Rational Interval -> (Map Edge (Either Text Bracket), [[Point]])
run answerTo intervals = reverse <$> runState (findEdges width answer intervals) []
  where
    answer points = Map.fromList [ (point, answerTo point) | point <- points ] <$ modify (points :)

-- | From 1/3 to 2/3 at tr X^2 = 1, and from 1/4 to 3/4 at tr X^2 = 2.
twoIntervals :: Map Rational Interval
twoIntervals = Map.fromList
  [ (1, MkInterval { lower = 1 % 3, upper = 2 % 3 }), (2, MkInterval { lower = 1 % 4, upper = 3 % 4 }) ]

-- | Allowed from 0.4 to 0.6 at tr X^2 = 1, and up to the ends of the
-- interval at tr X^2 = 2.
allowedPoint :: Point -> Bool
allowedPoint point
  | point.trXX == 1 = 2 % 5 <= point.k && point.k <= 3 % 5
  | otherwise       = 1 % 4 <= point.k && point.k <= 3 % 4

tests :: TestTree
tests =
  testGroup "Edge"
    [ testCase "each bracket has the width, and its ends are on the right sides of the edge" $ do
        let (found, _) = run (Right . allowedPoint) twoIntervals
            check trXX side edge = case found Map.! MkEdge { trXX = trXX, side = side } of
              Left why -> assertBool (show why) False
              Right b  -> do
                assertBool "the width" (abs (b.allowed - b.excluded) <= width)
                assertBool "the allowed end" (allowedPoint MkPoint { trXX = trXX, k = b.allowed })
                assertBool "the edge is between them" $
                  if side == Lower then b.excluded <= edge && edge <= b.allowed else b.allowed <= edge && edge <= b.excluded
        check 1 Lower (2 % 5)
        check 1 Upper (3 % 5)
        check 2 Lower (1 % 4)
        check 2 Upper (3 % 4)
    , testCase "all points of a step are asked at once, with few digits, and no point twice" $ do
        let (_, steps) = run (Right . allowedPoint) twoIntervals
            points = concat steps
        -- The middles, and then halves of at most 1/4 until 1/100000.
        assertBool (show (length steps)) (length steps <= 1 + 15)
        assertEqual "the second step" 4 (length (steps !! 1))
        assertEqual "different points" (length points) (Map.size (Map.fromList [ (point, ()) | point <- points ]))
        assertEqual "values off the grid" [] [ point.k | point <- points, denominator (100 * point.k / width) /= 1 ]
    , testCase "no edge is found where the middle is excluded" $ do
        let (found, _) = run (\point -> Right (allowedPoint point && point.trXX /= 1)) twoIntervals
        assertEqual "tr X^2 without edges" [1, 1] [ edge.trXX | (edge, Left _) <- Map.toList found ]
    , testCase "a point without an answer ends the search of its edge only" $ do
        let (found, _) = run (\point -> if point.trXX == 1 && point.k < 1 % 2 then Left "failed" else Right (allowedPoint point)) twoIntervals
        assertEqual "the edges that are not found" [MkEdge { trXX = 1, side = Lower }] (Map.keys (Map.filter isLeft found))
        assertEqual "the reason" (Left "failed") (found Map.! MkEdge { trXX = 1, side = Lower })
    , testCase "K is -tr P^2 / 36, and the bounds on it come from the least K and the least -K" $ do
        let key = pointKey 11 MkPoint { trXX = 8, k = 1 % 2 }
        assertEqual "the values" (Map.fromList [(Tr.trXX, 8), (Tr.trPP, -18)]) key.scanValues
        assertEqual "the objective" (vec (ObjTr Tr.trXXXX)) key.objective
        assertBool "a possible bound" (either (const False) (const True) (checkBound key))
        assertEqual "the interval" MkInterval { lower = 1 % 4, upper = 3 % 4 } (boundsOnK (solution 0.25) (solution (-0.75)))
    , testCase "a point is allowed with a solution, excluded without one, and unknown after a failure" $ do
        assertEqual "a solution" (Right True) (isAllowed (Right (solution 1)))
        assertEqual "no solution" (Right False) (isAllowed (Left NoSolutionExists))
        assertEqual "a failure" (Left "out of memory") (isAllowed (Left (Failed "out of memory")))
    ]
  where
    solution objective = MkSolution
      { primalObjective = objective, dualObjective = 0, dualityGap = 0, primalError = 0, dualError = 0 }
