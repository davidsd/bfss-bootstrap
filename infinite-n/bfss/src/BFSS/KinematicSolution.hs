{-# LANGUAGE DeriveAnyClass             #-}
{-# LANGUAGE DeriveGeneric              #-}
{-# LANGUAGE DerivingStrategies         #-}
{-# LANGUAGE GeneralizedNewtypeDeriving #-}
{-# LANGUAGE LambdaCase                 #-}
{-# LANGUAGE OverloadedRecordDot        #-}

-- | The kinematic solution: the relations among singlet correlators that
-- hold one operator at a time and are solved one orbit at a time.
--
-- "Kinematic" here means relations that follow from the structure of the
-- operators and from a symmetry of the state, before any equation of motion:
-- the cyclicity relations ("BFSS.Cyclicity"), which are identities of the trace
-- and of the canonical (anti)commutators, and the charge-conjugation relations
-- ("BFSS.ChargeConjugation"), the Ward identity of the symmetry @X -> -X^T, P
-- -> -P^T, psi -> -psi^T@. Each of them links an operator only to operators of
-- the same dihedral orbit of letter strings (rotations and reversals of
-- one another) at the same level, plus operators of
-- lower level (every (anti)commutator correction drops the level by 3), so the
-- relations of one orbit form a closed linear system once the lower levels are
-- solved, and the orbits of a level can be solved independently and in
-- parallel. The equations that couple many orbits, supersymmetry and gauge
-- invariance, are the dynamical equations ("BFSS.Susy", "BFSS.Gauge"),
-- solved level by level in "BFSS.DynamicalSolution"
-- afterwards on top of this solution. Gauge invariance is a symmetry too; the
-- split is by the shape of the equations, not by where they come from.
--
-- How a level is solved. An operator and its hermitian conjugate have the
-- same expectation value, so 'BFSS.Tr.canonicalizeHermitian' writes every trace
-- for the smaller of the two, and the pair counts as one unknown; this is a
-- renaming, not a relation to be solved. Strings of letters that are
-- rotations or reversals of one another form an orbit, named by its
-- representative, the smallest of them ('BFSS.Op.StringDihedralOrbit'), and one
-- orbit is solved at a time. Its equations are listed before any is
-- computed ('KinematicEquation', 'kinematicEquationGroup'):
--
-- 1. The cyclicity equation of every operator on every rotation of the
--    representative string. Each one gives the trace
--    of an operator in terms of the operator rotated by one letter, up to
--    terms of lower level. Followed around, they express every operator of
--    the orbit through the operators on the representative string.
--
-- 2. At odd levels, the charge-conjugation equation of the operators on
--    the representative string only, and of those only the smaller of each
--    conjugate pair. This is enough: charge conjugation respects products
--    and commutators, so it can be applied to the cyclicity identity
--    @tr (rot W) = tr W - corrections@ term by term, and that shows the
--    relation of a rotated operator to be the relation of the operator
--    itself, plus cyclicity relations of this orbit, plus identities among
--    lower-level products of traces, which vanish once the lower levels'
--    solution is substituted in step 4. So one relation is needed for each
--    family of operators that are rotations or conjugates of one another,
--    and the operators on the representative string supply that. Rotating
--    an operator by one letter moves it to the next rotation of the string,
--    so when the n rotations of the string are all different, each family
--    has exactly one operator on the representative string. When the
--    string comes back to itself sooner (@X P X P@ after two letters), a
--    family can have two or more operators there, and all of them get the
--    equation: a little more than needed, never less. A test
--    (@KinematicSolutionSpec@) compares with the relations of every
--    operator: every group has the same rank.
--
-- 3. Each equation is computed ('kinematicEquation') and the relations are
--    solved by row reduction, with the single traces of the level as the
--    unknowns and everything of lower level as knowns
--    ('solveKinematicEquations').
--
-- 4. The knowns are written in terms of the lower levels' solution
--    ('normalizeDoubleTrace'); the result is the orbit's part of the
--    level's solution.
--
-- The solution of a level expresses every singlet single-trace correlator
-- of that level in terms of a smaller set of free correlators of that and
-- lower levels and of products of traces of lower level. Levels are built
-- in order; the knowns of a level are the solution three levels down.
module BFSS.KinematicSolution
  ( KinematicEquation (..)
  , kinematicEquationGroup
  , kinematicEquationGroupSizeBound
  , kinematicEquation
  , KinematicSolution (..)
  , solveKinematicEquations
  , solveKinematicEquationGroup
  , normalizeDoubleTrace
  , solveOrbit
  , kinematicSolutionLevel
  , substituteKinematicSolutionMultiTr
  ) where

import BFSS.ChargeConjugation     (chargeConjugationEquation)
import BFSS.Cyclicity             (cyclicityEquation)
import BFSS.Op                    (Op, StringDihedralOrbit (..), hermitianConjugate,
                                   countSingletOps, singletOpsFromLetters,
                                   stringCyclicOrbit, stringDihedralOrbitsAtLevel,
                                   stringLevel)
import BFSS.Tr                    (MultiTr, Tr, TracePolynomial, fromSingleTr,
                                   substituteMultiTr)
import BFSS.Util                  (mapTerms)
import Bootstrap.Math.FreeVect    (FreeVect)
import Bootstrap.Math.HalfInteger (HalfInteger, isOddInteger)
import Bootstrap.Math.MonoidRing  qualified as MonoidRing
import Data.Aeson                 (ToJSON)
import Data.Binary                (Binary)
import Data.Map.Strict            (Map)
import Data.Map.Strict            qualified as Map
import Data.MemoTrie              (memo)
import Data.Set                   qualified as Set
import Data.Store                 (Store)
import GHC.Generics               (Generic)
import Math.SparseReduce          (sparseReduce)
import SparseRREF.SparseMatrix    (RrefOptions (..), Threads (..),
                                   defaultRrefOptions)

-- | One equation of an orbit's group, named before it is computed: the
-- cyclicity equation or the charge-conjugation equation of an operator.
-- 'kinematicEquation' computes it. The build computes an orbit's equations in
-- slices of this list ("BFSS.Build.KinematicSolution").
data KinematicEquation
  = CyclicityEquation Op
  | ChargeConjugationEquation Op
  deriving (Eq, Ord, Show, Generic, Binary, ToJSON)

-- | The equations of one orbit, steps 1 and 2 of the module header: the
-- cyclicity equation of every operator of the orbit, then, at odd levels,
-- the charge-conjugation equation of the representatives, the operators on
-- the representative string that are the smaller of their conjugate pair.
--
-- Why odd levels only: once both sides are written with 'canonicalizeHermitian',
-- the charge-conjugation relation of an operator W reads
-- @tr W = (-1)^level tr W + (contractions three levels down)@, as
-- Zechuan Zheng observed. At odd level it fixes the operator
-- outright, @2 tr W = contractions@, so odd levels add no free variables.
-- At even level the two sides cancel and what is left is a relation among
-- knowns only, which determines nothing here, so computing it would be
-- wasted; it is a check on the lower levels, which the test
-- @KinematicSolutionSpec@ makes.
kinematicEquationGroup :: StringDihedralOrbit -> [KinematicEquation]
kinematicEquationGroup (MkStringDihedralOrbit representative) = cyclicityEquations <> chargeConjugationEquations
  where
    cyclicityEquations =
      [ CyclicityEquation op
      | letters <- Set.toList (stringCyclicOrbit representative)
      , op <- singletOpsFromLetters letters
      ]
    chargeConjugationEquations =
      [ ChargeConjugationEquation op
      | op <- singletOpsFromLetters representative
      , lteConjugate op
      , isOddInteger (stringLevel representative)
      ]
    lteConjugate op = case hermitianConjugate op of
      (op', _) -> op <= op'

-- | About how many equations 'kinematicEquationGroup' has, without building them:
-- exactly the number of cyclicity equations (one per operator on each
-- distinct rotation of the representative, counted by 'countSingletOps')
-- and, at an odd level, one charge-conjugation equation per operator on
-- the representative, where the group has one per operator that
-- 'BFSS.Tr.canonicalizeHermitian' keeps,
-- about half of them. So exact at even levels and a modest overcount at
-- odd ones: enough for a memory estimate. The chunks that must cover the
-- equations exactly use the list itself.
kinematicEquationGroupSizeBound :: StringDihedralOrbit -> Integer
kinematicEquationGroupSizeBound (MkStringDihedralOrbit representative) =
  sum (map countSingletOps (Set.toList (stringCyclicOrbit representative)))
  + (if isOddInteger (stringLevel representative) then countSingletOps representative else 0)

-- | Compute one equation: a relation with the single traces of the
-- operator's level on the 'Left' (the unknowns) and everything of lower
-- level on the 'Right' (the knowns).
kinematicEquation :: KinematicEquation -> FreeVect (Either Tr MultiTr) Rational
kinematicEquation = \case
  CyclicityEquation op         -> cyclicityEquation op
  ChargeConjugationEquation op -> chargeConjugationEquation op

-- | Step 3: solve one orbit's relations for as many of its single traces
-- as they determine. Each solved trace comes out as a combination of the
-- orbit's remaining traces and of the knowns, which still have to be
-- written in terms of the lower levels' solution ('normalizeDoubleTrace').
-- A combination of relations that has knowns only is ignored: whether it holds
-- is what the test @KinematicSolutionSpec@ checks.
-- The relations are those of 'kinematicEquationGroup', computed here or read
-- from files. The row reduction
-- runs on the given threads: one for the tests and tools
-- ('solveKinematicEquationGroup'), the task's share of the node in a build.
solveKinematicEquations :: Threads -> [FreeVect (Either Tr MultiTr) Rational] -> Map Tr (FreeVect (Either Tr MultiTr) Rational)
solveKinematicEquations threads equations =
  Map.mapKeysMonotonic expectSingleTr $
  sparseReduce defaultRrefOptions { threads = threads } compare maySolveFor equations
  where
    maySolveFor = \case
      Left _  -> True
      Right _ -> False
    expectSingleTr = \case
      Left v  -> v
      Right _ -> error "solveKinematicEquations: impossible: a known is never solved for"

-- | Compute and solve one orbit's relations.
solveKinematicEquationGroup :: StringDihedralOrbit -> Map Tr (FreeVect (Either Tr MultiTr) Rational)
solveKinematicEquationGroup orbit = solveKinematicEquations (NumThreads 1) (map kinematicEquation (kinematicEquationGroup orbit))

newtype KinematicSolution = MkKinematicSolution (Map Tr TracePolynomial)
  deriving newtype (Eq, Ord, Show, Binary, Store, Semigroup, Monoid)

substituteKinematicSolutionMultiTr :: KinematicSolution -> MultiTr -> TracePolynomial
substituteKinematicSolutionMultiTr (MkKinematicSolution solution) = substituteMultiTr solution

-- | Step 4: write the knowns of a solved orbit in terms of the lower
-- levels' solution, so that the result is in terms of free correlators
-- only.
normalizeDoubleTrace
  :: KinematicSolution
  -> Map Tr (FreeVect (Either Tr MultiTr) Rational)
  -> KinematicSolution
normalizeDoubleTrace lowerLevelSolution solved =
  MkKinematicSolution $ Map.map (mapTerms substKnown) solved
  where
    substKnown :: Either Tr MultiTr -> TracePolynomial
    substKnown (Left tr)   = MonoidRing.monomial (fromSingleTr tr)
    substKnown (Right mtr) = substituteKinematicSolutionMultiTr lowerLevelSolution mtr

-- | The solution of an orbit: its relations solved, and what they give
-- written in the free expectation values with the lower levels' solution.
solveOrbit
  :: KinematicSolution
  -> StringDihedralOrbit
  -> KinematicSolution
solveOrbit lowerLevelSolution orbit =
  normalizeDoubleTrace lowerLevelSolution (solveKinematicEquationGroup orbit)

-- | The solution of every level up to the given one, memoized for the
-- process.
kinematicSolutionLevel :: HalfInteger -> KinematicSolution
kinematicSolutionLevel = memo $ \level ->
  if level <= 0 then mempty else
    kinematicSolutionLevel (level - 1)
    <> foldMap
         (solveOrbit (kinematicSolutionLevel (level - 3)))
         (stringDihedralOrbitsAtLevel level)
