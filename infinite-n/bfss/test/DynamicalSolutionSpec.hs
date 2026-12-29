-- | The gauge equations written for one string per family of strings that
-- are rotations or reversals of one another
-- ('BFSS.DynamicalSolution.gaugeEquationsAtLevel') give the solution of the gauge
-- equations of every string, and every equation left out reduces to zero
-- under that solution.
module DynamicalSolutionSpec
  ( tests
  ) where

import BFSS.DynamicalSolution     (DynamicalEquation, DynamicalSolution (..),
                                   dynamicalEquationsAtLevel, dynamicalEquationNormalized,
                                   gaugeEquationsAtLevel, gaugeEquationsOnEveryString,
                                   reduceWithSolutions,
                                   solveDynamicalEquationsUpToLevelWith, susyEquationsAtLevel)
import BFSS.KinematicSolution     (kinematicSolutionLevel)
import BFSS.Tr                    (Tr, fromSingleTr, trPP, trXX)
import Bootstrap.Math.HalfInteger (HalfInteger)
import Bootstrap.Math.FreeVect    (vec)
import Bootstrap.Math.MonoidRing  (MonoidRing (..))
import Control.Monad              (forM_)
import Data.Map.Strict            qualified as Map
import Data.Set                   qualified as Set
import Data.Store                 qualified as Store
import SparseRREF.SparseMatrix    (RrefOptions (..), Threads (..),
                                   defaultRrefOptions)
import Test.Tasty                 (TestTree, testGroup)
import Test.Tasty.HUnit           (assertBool, assertEqual, testCase)

opts1 :: RrefOptions
opts1 = defaultRrefOptions { threads = NumThreads 1 }

scanOps :: [Tr]
scanOps = [trXX, trPP]

levels :: [HalfInteger]
levels = [4, 6, 8]

-- | The equations of a level with the gauge equations of every string.
everyString :: HalfInteger -> [DynamicalEquation]
everyString l = if null (dynamicalEquationsAtLevel l) then [] else susyEquationsAtLevel l <> gaugeEquationsOnEveryString l

-- | Every relation of one solution (a pivot minus its expression) vanishes
-- under the other.
containedIn :: HalfInteger -> DynamicalSolution -> DynamicalSolution -> Bool
containedIn level (MkDynamicalSolution a) b =
  all (\(p, e) -> getMonoidRing (reduceWithSolutions kinematicSolution b (vec (fromSingleTr p) - getMonoidRing e)) == 0) (Map.toList a)
  where kinematicSolution = kinematicSolutionLevel level

tests :: TestTree
tests = testGroup "DynamicalSolution"
  [ testCase "the gauge equations of one string per family are a subset of those of every string" $
      forM_ levels $ \l ->
        assertBool ("level " <> show l) (Set.fromList (gaugeEquationsAtLevel l) `Set.isSubsetOf` Set.fromList (gaugeEquationsOnEveryString l))

  , testCase "one string per family gives the solution of every string" $
      forM_ levels $ \l -> do
        let full = solveDynamicalEquationsUpToLevelWith everyString opts1 l scanOps
            reduced = solveDynamicalEquationsUpToLevelWith dynamicalEquationsAtLevel opts1 l scanOps
            MkDynamicalSolution fullMap = full
            MkDynamicalSolution reducedMap = reduced
        assertEqual ("pivots at level " <> show l) (Map.size fullMap) (Map.size reducedMap)
        assertBool ("relations of every string hold in the reduced solution, level " <> show l) (containedIn l full reduced)
        assertBool ("reduced relations hold in the solution of every string, level " <> show l) (containedIn l reduced full)

  , testCase "no scan operator is solved for" $
      forM_ levels $ \l -> do
        let MkDynamicalSolution solution = solveDynamicalEquationsUpToLevelWith dynamicalEquationsAtLevel opts1 l scanOps
        assertEqual ("level " <> show l) [] (filter (`Map.member` solution) scanOps)

  , testCase "the level-6 solution survives the store" $ do
      let solution = solveDynamicalEquationsUpToLevelWith dynamicalEquationsAtLevel opts1 6 scanOps
      assertEqual "store round trip" solution (Store.decodeEx (Store.encode solution))

  , testCase "every gauge equation left out reduces to zero under the reduced solution" $
      forM_ levels $ \l -> do
        let reduced = solveDynamicalEquationsUpToLevelWith dynamicalEquationsAtLevel opts1 l scanOps
            below = solveDynamicalEquationsUpToLevelWith dynamicalEquationsAtLevel opts1 (l - 3) scanOps
            kinematicSolution = kinematicSolutionLevel l
            leftOut = Set.toList (Set.fromList (gaugeEquationsOnEveryString l) `Set.difference` Set.fromList (gaugeEquationsAtLevel l))
        forM_ leftOut $ \equation ->
          assertEqual ("level " <> show l <> ", " <> show equation) 0
            (getMonoidRing (reduceWithSolutions kinematicSolution reduced (dynamicalEquationNormalized kinematicSolution below equation)))
  ]
