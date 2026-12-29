{-# LANGUAGE OverloadedRecordDot #-}
{-# LANGUAGE TypeApplications    #-}
-- | Charge conjugation ('BFSS.ChargeConjugation'): the reordering is an
-- involution on every singlet operator up to level 6, does nothing to an
-- operator of one or two letters, and leaves a trace alone when the factors are
-- already in the matrix order. The sector bases of the positivity blocks are C
-- eigenvectors, together as large as the block, and orthogonal between the
-- sectors.
module ChargeConjugationSpec
  ( tests
  ) where

import BFSS.Build.SingletVev     (vevOf)
import BFSS.Chain                (conjugateChain)
import BFSS.ChargeConjugation    (CParity (..), adjointSectorBases,
                                  chargeConjugate, chargeConjugateOpen,
                                  chargeConjugationEquation, normalOrder,
                                  positivitySectorBases, reverseChainStruct)
import BFSS.Cyclicity            (cyclicityEquation, cyclicityEquationGroup)
import BFSS.DynamicalSolution    (DynamicalSolution, dynamicalEquationsAtLevel, reduceWithSolutions,
                                  solveDynamicalEquationsUpToLevel)
import BFSS.InnerProduct         (opExprInnerProduct, opInnerProduct)
import BFSS.KinematicSolution    (KinematicSolution (..), kinematicEquation,
                                  kinematicEquationGroup, kinematicSolutionLevel)
import BFSS.Level                (Level (..), adjointMatrixOpsForLevel,
                                  matrixOpsForLevel)
import BFSS.Op                   (Letter (..), Op (..),
                                  StringDihedralOrbit (..), hermitianConjugate,
                                  openOpsFromLetters, openOpsUpToLevel,
                                  singletOpsAtLevel, singletOpsFromLetters,
                                  stringCyclicOrbit, stringDihedralOrbit,
                                  stringDihedralOrbitsAtLevel)
import BFSS.Susy                 (OpOpenSpinor (..), commutatorQExpr,
                                  commutatorQOpen)
import BFSS.Tr                   (MultiTr, OpenExpr, Tr (MkTr),
                                  canonicalizeHermitian,
                                  canonicalizeHermitianMultiTr, fromSingleTr,
                                  idOp, multiTrFromOp, multiTrToTermList,
                                  toSingleTr, trPP, trXX, unTr)
import BFSS.Util                 (mapTerms)
import Bootstrap.Math.FreeVect   (FreeVect, vec, (*^))
import Bootstrap.Math.FreeVect   qualified as FreeVect
import Bootstrap.Math.MonoidRing (MonoidRing (..))
import Control.Monad             (forM_, when)
import Data.Map.Strict           qualified as Map
import Data.Sequence             qualified as Seq
import Data.Set                  qualified as Set
import Math.SparseReduce         (sparseReduce)
import SparseRREF.SparseMatrix   (RrefOptions (..), Threads (..),
                                  defaultRrefOptions)
import Test.Tasty                (TestTree, testGroup)
import Test.Tasty.HUnit          (assertBool, assertEqual, testCase)

-- | The charge conjugate of a product of traces: the product of the conjugates.
chargeConjugateMulti :: MultiTr -> FreeVect MultiTr Rational
chargeConjugateMulti = foldr (FreeVect.multiplyWith (<>) . chargeConjugate . unTr) (vec mempty) . multiTrToTermList

-- | C applied to a combination of (closed traces, open operator) terms: the
-- closed traces are C-invariant c-numbers, the open operator is conjugated.
chargeConjugateOpenTerms :: OpenExpr -> OpenExpr
chargeConjugateOpenTerms = mapTerms (\(m, op) -> FreeVect.mapBasis (\(m', op') -> (m <> m', op')) (chargeConjugateOpen op))

opts1 :: RrefOptions
opts1 = defaultRrefOptions { threads = NumThreads 1 }

-- | The terms of a combination with no closed-trace factor.
topLevel :: FreeVect (MultiTr, a) Rational -> FreeVect (MultiTr, a) Rational
topLevel = FreeVect.fromMap . Map.filterWithKey (\(m, _) _ -> m == idOp) . FreeVect.toMap

tests :: TestTree
tests = testGroup "ChargeConjugation"
  [ testCase "C sends each letter to minus itself" $
      forM_ [X, P, Ψ] $ \letter -> forM_ (concat (Map.elems (openOpsFromLetters (Seq.singleton letter)))) $ \op ->
        assertEqual (show op) (negate (vec (idOp, op))) (chargeConjugateOpen op)
  , testCase "C commutes with hermitian conjugation and time reversal on every singlet operator up to level 6, up to cyclicity" $
      -- hermitianConjugate gives the conjugate operator op' and the sign c with
      -- Z2(tr op) = c tr op'. C commutes with the Z2, so C(tr op') is
      -- c Z2(C(tr op)), and once every trace is written for the smaller of
      -- itself and its conjugate (canonicalizeHermitianMultiTr, which removes the
      -- Z2) the two sides agree as operators. As combinations of traces
      -- they can differ by cyclic rotations of a trace, because
      -- chargeConjugate returns the reversed operator with its SO(9) chain
      -- re-rooted; so the difference is reduced with the kinematic solution
      -- of the level, which contains the cyclicity relations.
      forM_ [2, 3, 4, 5, 6] $ \l -> forM_ (Set.toList (singletOpsAtLevel l)) $ \op -> do
        let (op', c) = hermitianConjugate op
            canonical = mapTerms canonicalizeHermitianMultiTr
            difference = c *^ canonical (chargeConjugate op) - canonical (chargeConjugate op')
        assertEqual (show op) 0 (getMonoidRing (reduceWithSolutions (kinematicSolutionLevel l) (mempty :: DynamicalSolution) difference))
  , testCase "C commutes with Q on every open operator up to level 3, at the top level" $ do
      -- C(Q O) and Q(C O) as combinations of operators with Q's index at
      -- the end of the chain, compared on the terms with no closed-trace
      -- factor (Q acting on the closed traces of the other terms is not
      -- computed, see commutatorQExpr). With psi -> psi^T instead of
      -- -psi^T the two sides would differ by a sign.
      let ops = concat (Map.elems (openOpsUpToLevel 3))
          cThenQ op = topLevel (commutatorQExpr (chargeConjugateOpen op))
          qThenC op = topLevel $ mapTerms (\(MkOpOpenSpinor qo) -> FreeVect.mapBasis (\(m, o) -> (m, MkOpOpenSpinor o)) (chargeConjugateOpen qo)) (commutatorQOpen op)
      assertBool "the variations are not all zero" (any ((/= 0) . cThenQ) ops)
      forM_ ops $ \op -> assertEqual (show op) (cThenQ op) (qThenC op)
  , testCase "C is a symmetry of the correlators: every charge-conjugation relation reduces to zero under the full solution, levels 2 to 6" $
      forM_ [2, 3, 4, 5, 6] $ \l -> do
        let kinematicSolution = kinematicSolutionLevel l
            dynamicalSolution = solveDynamicalEquationsUpToLevel opts1 l [trXX, trPP]
        forM_ (Set.toList (singletOpsAtLevel l)) $ \op ->
          assertEqual (show op) 0
            (getMonoidRing (reduceWithSolutions kinematicSolution dynamicalSolution (FreeVect.mapBasis (either fromSingleTr id) (chargeConjugationEquation op))))
  , testCase "open operators: charge conjugation is an involution up to level 3" $
      forM_ (concat (Map.elems (openOpsUpToLevel 3))) $ \op ->
        assertEqual (show op) (vec (idOp, op)) (chargeConjugateOpenTerms (chargeConjugateOpen op))
  , testCase "levels 5, 7, 9: the sector bases are C eigenvectors and together a basis of the block" $
      forM_ [5, 7, 9] $ \l -> forM_ (Map.toList (matrixOpsForLevel (MkLevel l))) $ \(weight, ops) -> do
        let
          sectors = positivitySectorBases (MkLevel l) Map.! weight
          evens = sectors Map.! Even
          odds = sectors Map.! Odd
          label = "level " <> show l <> ", block " <> show weight
        assertEqual (label <> ": the sector sizes add up to the block") (length ops) (length evens + length odds)
        forM_ evens $ \v -> assertEqual (label <> ": C-even vector") v (chargeConjugateOpenTerms v)
        forM_ odds $ \v -> assertEqual (label <> ": C-odd vector") (negate v) (chargeConjugateOpenTerms v)
        assertEqual (label <> ": the sector bases are independent") (length ops)
          (Map.size (sparseReduce opts1 compare (const True) (evens <> odds)))
  , testCase "even levels 2, 4, 6: the charge-conjugation relations add nothing to an orbit's cyclicity relations" $
      -- Once both sides are canonicalized under hermiticity the relation
      -- reads tr W = (-1)^level tr W + contractions, up to a rotation of the
      -- SO(9) chain, which the orbit's cyclicity relations supply; so at
      -- even level the relation is in their span, and kinematicEquationGroup
      -- leaves it out.
      forM_ [2, 4, 6] $ \l -> forM_ (Set.toList (stringDihedralOrbitsAtLevel l)) $ \orbit -> do
        let
          letters = orbit.representative
          ops = [ op | letters' <- Set.toList (stringCyclicOrbit letters), op <- singletOpsFromLetters letters' ]
          solveWith = sparseReduce opts1 compare (either (const True) (const False))
        assertEqual (show letters)
          (solveWith (map cyclicityEquation ops))
          (solveWith (map cyclicityEquation ops <> map chargeConjugationEquation ops))
  , testCase "odd levels 3, 5, 7: every singlet operator is fixed by the kinematic solution" $
      -- At odd level the relation fixes the operator outright, 2 tr W =
      -- contractions, or, for an operator whose reversal is a rotation of
      -- itself, cyclicity and hermiticity fix it; either way odd levels add
      -- no free variables.
      forM_ [3, 5, 7] $ \l -> do
        let
          MkKinematicSolution solution = kinematicSolutionLevel l
          canonicalTraces = Set.fromList [ tr | op <- Set.toList (singletOpsAtLevel l), (tr, _) <- FreeVect.toList (canonicalizeHermitian (MkTr op)) ]
        forM_ (Set.toList canonicalTraces) $ \tr ->
          assertBool ("level " <> show l <> ": " <> show tr <> " is solved") (Map.member tr solution)
  , testCase "odd levels have no dynamical equations and the solution of an odd level is the one below" $
      forM_ [3, 5, 7] $ \l -> do
        assertEqual ("equations at level " <> show l) [] (dynamicalEquationsAtLevel l)
        assertEqual ("solution at level " <> show l)
          (solveDynamicalEquationsUpToLevel opts1 (l - 1) [trXX, trPP])
          (solveDynamicalEquationsUpToLevel opts1 l [trXX, trPP])
  , testCase "levels 5, 7, 9: the adjoint sector bases are C eigenvectors and together a basis of the block" $
      forM_ [5, 7, 9] $ \l -> forM_ (Map.toList (adjointMatrixOpsForLevel (MkLevel l))) $ \(weight, ops) -> do
        let
          sectors = adjointSectorBases (MkLevel l) Map.! weight
          evens = sectors Map.! Even
          odds = sectors Map.! Odd
          label = "level " <> show l <> ", adjoint block " <> show weight
        assertEqual (label <> ": the sector sizes add up to the block") (length ops) (length evens + length odds)
        forM_ evens $ \v -> assertEqual (label <> ": C-even vector") v (chargeConjugateOpenTerms v)
        forM_ odds $ \v -> assertEqual (label <> ": C-odd vector") (negate v) (chargeConjugateOpenTerms v)
        assertEqual (label <> ": the sector bases are independent") (length ops)
          (Map.size (sparseReduce opts1 compare (const True) (evens <> odds)))
  , testCase "level 7: the C-odd singlet adjoint vectors have zero vev" $ do
      let
        kinematicSolution = kinematicSolutionLevel 7
        dynamicalSolution = solveDynamicalEquationsUpToLevel opts1 7 [trXX, trPP]
      forM_ (adjointSectorBases (MkLevel 7) Map.! 0 Map.! Odd) $ \v ->
        assertEqual ("vev of a C-odd vector " <> show v) 0 (getMonoidRing (reduceWithSolutions kinematicSolution dynamicalSolution (vevOf v)))
  , testCase "levels 7 and 9: the unit and the scan operators of the singlet adjoint block are C-even basis vectors by themselves" $
      forM_ [7, 9] $ \l -> do
        let
          ops = adjointMatrixOpsForLevel (MkLevel l) Map.! 0
          singleWords = [ op | v <- adjointSectorBases (MkLevel l) Map.! 0 Map.! Even, [((m, op), 1)] <- [FreeVect.toList v], m == idOp ]
          isScanOp op = toSingleTr (multiTrFromOp op) `elem` map Just [trXX, trPP]
          isUnit (MkOp letters _) = Seq.null letters
        assertBool ("level " <> show l <> ": the unit operator") (any isUnit singleWords)
        assertEqual ("level " <> show l <> ": the scan operators present in the block")
          (filter isScanOp ops) (filter isScanOp singleWords)
  , testCase "level 5: the sectors are orthogonal, and their entries are the block's in the new basis" $ do
      let
        kinematicSolution = kinematicSolutionLevel 5
        dynamicalSolution = solveDynamicalEquationsUpToLevel opts1 5 [trXX, trPP]
        -- The entry by bilinearity from the block's own entries, valid when
        -- every term of both vectors is an open operator with no closed-trace
        -- factor (checked below: at this level that is always so).
        expanded v w = sum
          [ MkMonoidRing ((cv * cw) *^ getMonoidRing (opInnerProduct kinematicSolution dynamicalSolution ov ow))
          | ((_, ov), cv) <- FreeVect.toList v, ((_, ow), cw) <- FreeVect.toList w ]
      forM_ (Map.toList (positivitySectorBases (MkLevel 5))) $ \(weight, sectors) -> do
        let evens = sectors Map.! Even
            odds = sectors Map.! Odd
        forM_ (evens <> odds) $ \v ->
          assertBool ("a closed-trace factor in block " <> show weight) (all ((== idOp) . fst . fst) (FreeVect.toList v))
        forM_ evens $ \v -> forM_ odds $ \w ->
          assertEqual ("cross term in block " <> show weight) 0 (getMonoidRing (opExprInnerProduct kinematicSolution dynamicalSolution v w))
        forM_ (evens <> odds) $ \v -> forM_ (evens <> odds) $ \w ->
          assertEqual ("entry in block " <> show weight) (expanded v w) (opExprInnerProduct kinematicSolution dynamicalSolution v w)
        assertBool ("block " <> show weight <> " has a nonzero sector") (not (null evens) || not (null odds))
  , testCase "the factors in matrix order are the trace itself" $
      forM_ [2, 3, 4, 5] $ \l -> forM_ (Set.toList (singletOpsAtLevel l)) $ \op@(MkOp letters chain) ->
        assertEqual (show op) (vec (multiTrFromOp op)) (normalOrder letters (vec chain) [0 .. Seq.length letters - 1])
  , testCase "an operator of one or two letters is invariant" $
      forM_ [2, 3, 4] $ \l -> forM_ (Set.toList (singletOpsAtLevel l)) $ \op@(MkOp letters _) ->
        when (Seq.length letters <= 2) $ assertEqual (show op) 0 (chargeConjugationEquation op)
  , testCase "the relations of one- and two-letter operators add nothing to cyclicity" $
      forM_ [[X], [P], [X, X], [X, P], [P, X], [P, P], [Ψ, Ψ]] $ \letters -> do
        let string = Seq.fromList letters
            solveWith = sparseReduce opts1 compare (either (const True) (const False))
        assertEqual (show letters)
          (solveWith (Map.elems (cyclicityEquationGroup string)))
          (solveWith (map kinematicEquation (kinematicEquationGroup (stringDihedralOrbit string))))
  , testCase "reversing a singlet chain by adjacent swaps gives the conjugate chain" $
      forM_ [2, 3, 4, 5, 6] $ \l -> forM_ (Set.toList (singletOpsAtLevel l)) $ \op@(MkOp _ chain) ->
        assertEqual (show op) (conjugateChain chain) (reverseChainStruct chain)
  , testCase "charge conjugation is an involution on every singlet operator up to level 6" $
      forM_ [2, 3, 4, 5, 6] $ \l -> forM_ (Set.toList (singletOpsAtLevel l)) $ \op ->
        assertEqual (show op) (vec (multiTrFromOp op)) (mapTerms chargeConjugateMulti (chargeConjugate op))
  ]
