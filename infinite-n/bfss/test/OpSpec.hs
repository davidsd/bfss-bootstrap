module OpSpec
  ( tests
  ) where

import BFSS.Cyclicity             (cyclicityEquationGroup)
import BFSS.KinematicSolution     (solveKinematicEquationGroup)
import BFSS.Op
import BFSS.Tr
import BFSS.Util                  (mapTerms)
import Bootstrap.Math.FreeVect    (FreeVect, vec)
import Data.Map.Strict            qualified as Map
import Data.Sequence              qualified as Seq
import Data.Set                   qualified as Set
import Test.Tasty                 (TestTree, testGroup)
import Test.Tasty.HUnit           (assertBool, assertEqual, testCase)

substituteCyclicityEquationGroupSolution
  :: Map.Map Tr (FreeVect (Either Tr MultiTr) Rational)
  -> FreeVect (Either Tr MultiTr) Rational
  -> FreeVect (Either Tr MultiTr) Rational
substituteCyclicityEquationGroupSolution solutions =
  mapTerms substituteTerm
  where
    substituteTerm (Left tr) =
      Map.findWithDefault (vec (Left tr)) tr solutions
    substituteTerm (Right multiTr) =
      vec (Right multiTr)

assertSolveCyclicityEquationGroupSolves :: Seq.Seq Letter -> IO ()
assertSolveCyclicityEquationGroupSolves letters = do
  let equations = Map.elems (cyclicityEquationGroup letters)
      solutions = solveKinematicEquationGroup (stringDihedralOrbit letters)
  assertBool "expected at least one cyclicity solution" (not (Map.null solutions))
  mapM_
    (\equation ->
      assertEqual
        "substituting solveKinematicEquationGroup should satisfy cyclicityEquationGroup"
        (0 :: FreeVect (Either Tr MultiTr) Rational)
        (substituteCyclicityEquationGroupSolution solutions equation))
    equations

assertSolveCyclicityEquationGroupEmpty :: Seq.Seq Letter -> IO ()
assertSolveCyclicityEquationGroupEmpty letters = do
  assertEqual "expected no cyclicity equations" 0 (Map.size (cyclicityEquationGroup letters))
  assertEqual "expected no cyclicity solutions" 0 (Map.size (solveKinematicEquationGroup (stringDihedralOrbit letters)))

tests :: TestTree
tests =
  testGroup
    "Op"
    [ testCase "solveKinematicEquationGroup returns implied relations" $ do
        assertSolveCyclicityEquationGroupSolves (Seq.fromList [X, P])
    , testCase "solveKinematicEquationGroup returns implied relations for reversed pair" $ do
        assertSolveCyclicityEquationGroupSolves (Seq.fromList [P, X])
    , testCase "solveKinematicEquationGroup solves every cyclic rotation of [X,P]" $ do
        let cyclicInputs = Set.toList (stringCyclicOrbit (Seq.fromList [X, P]))
        mapM_ assertSolveCyclicityEquationGroupSolves cyclicInputs
    , testCase "solveKinematicEquationGroup solves [X,X,P,P]" $ do
        assertSolveCyclicityEquationGroupSolves (Seq.fromList [X, X, P, P])
    , testCase "solveKinematicEquationGroup solves every cyclic rotation of [X,X,P,P]" $ do
        let cyclicInputs = Set.toList (stringCyclicOrbit (Seq.fromList [X, X, P, P]))
        mapM_ assertSolveCyclicityEquationGroupSolves cyclicInputs
    , testCase "solveKinematicEquationGroup solves every cyclic rotation of alternating [X,P,X,P]" $ do
        let cyclicInputs = Set.toList (stringCyclicOrbit (Seq.fromList [X, P, X, P]))
        mapM_ assertSolveCyclicityEquationGroupSolves cyclicInputs
    , testCase "solveKinematicEquationGroup handles strings with Ψ and no cyclicity equations: [X,P,Ψ]" $ do
        assertSolveCyclicityEquationGroupEmpty (Seq.fromList [X, P, Ψ])
    , testCase "solveKinematicEquationGroup handles strings with Ψ and no cyclicity equations: [Ψ,X,P]" $ do
        assertSolveCyclicityEquationGroupEmpty (Seq.fromList [Ψ, X, P])
    , testCase "solveKinematicEquationGroup solves Ψ case: [X,Ψ,Ψ]" $ do
        assertSolveCyclicityEquationGroupSolves (Seq.fromList [X, Ψ, Ψ])
    , testCase "solveKinematicEquationGroup solves Ψ case: [X,P,Ψ,Ψ]" $ do
        assertSolveCyclicityEquationGroupSolves (Seq.fromList [X, P, Ψ, Ψ])
    ]
