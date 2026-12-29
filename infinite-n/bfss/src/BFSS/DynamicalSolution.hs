{-# LANGUAGE GeneralizedNewtypeDeriving #-}
{-# LANGUAGE TypeApplications           #-}
{-# OPTIONS_GHC -fplugin=Hyperion.Static.Plugin #-}
{-# LANGUAGE DataKinds                  #-}
{-# LANGUAGE DeriveAnyClass             #-}
{-# LANGUAGE DerivingStrategies         #-}
{-# LANGUAGE LambdaCase                 #-}
{-# LANGUAGE OverloadedRecordDot        #-}
{-# LANGUAGE StaticPointers             #-}

-- | The dynamical solution: the supersymmetry equations ("BFSS.Susy") and
-- the gauge equations ("BFSS.Gauge"), which relate correlators of operators
-- from many different orbits, solved level by level on top of the kinematic
-- solution ("BFSS.KinematicSolution", whose header explains how the two
-- kinds of relation are divided).
--
-- How a level is solved:
--
-- 1. The equations of the level are listed before any is computed
--    ('DynamicalEquation', 'dynamicalEquationsAtLevel'). Odd levels have none, because the
--    kinematic solution fixes every operator of an odd level (see
--    "BFSS.KinematicSolution").
--
-- 2. Each equation is computed ('dynamicalEquationUnNormalized') and then every
--    correlator in it is rewritten with the kinematic solution of the level
--    and with the dynamical solution three levels down, so that only free
--    correlators remain ('dynamicalEquationNormalized', 'reduceWithSolutions').
--
-- 3. The equations are solved by row reduction ('solveDynamicalEquations'). The
--    unknowns are ordered so that the pivots fall on the correlators we
--    would rather eliminate ('dynamicalOrderingKey'): higher level first, then
--    fewer fermions, then more X. A pivot is always a single trace, and
--    never a scan operator ('isDynamicalPivot'), whose correlators stay as
--    variables of the SDP.
--
-- 4. The solution of a level is the solution of the level below with the
--    new pivots added ('solveDynamicalEquationsUpToLevel'). The build does the same in
--    tasks ("BFSS.Build.DynamicalSolution").
module BFSS.DynamicalSolution
  ( DynamicalEquation (..)
  , dynamicalEquationsAtLevel
  , susyEquationsAtLevel
  , gaugeEquationsAtLevel
  , gaugeEquationsOnEveryString
  , dynamicalEquationUnNormalized
  , dynamicalEquationNormalized
  , DynamicalSolution (..)
  , shardOfPivot
  , substituteDynamicalSolutionMultiTr
  , reduceWithSolutions
  , solveDynamicalEquations
  , dynamicalColumnOrder
  , isDynamicalPivot
  , dynamicalPivotTr
  , solveDynamicalEquationsUpToLevel
  , solveDynamicalEquationsUpToLevelWith
  ) where

import BFSS.Level                 (Level)
import Math.FreeVectRational      qualified as VectQ
import BFSS.Gauge                 (gaugeEquation)
import BFSS.KinematicSolution     (KinematicSolution (..),
                                   kinematicSolutionLevel,
                                   substituteKinematicSolutionMultiTr)
import BFSS.Op                    (Letter (..), Op (..),
                                   StringDihedralOrbit (..), singletOpsAtLevel,
                                   singletOpsFromLetters,
                                   stringDihedralOrbitsAtLevel)
import BFSS.Susy                  (susyEquation)
import BFSS.Shard                 (Shard (..), shardOfString)
import BFSS.Tr                    (MultiTr, Tr, TracePolynomial, TrSpinor,
                                   canonicalizeHermitianMultiTr, fromSingleTr,
                                   multiTrLevel, multiTrToOps,
                                   substituteMultiTr, toSingleTr, trLevel,
                                   trSpinorDihedralRepresentativesAtLevel, unTr)
import Bootstrap.Math.FreeVect    (FreeVect)
import Bootstrap.Math.FreeVect    qualified as FreeVect
import Bootstrap.Math.HalfInteger (HalfInteger, fromHalfInteger)
import Bootstrap.Math.MonoidRing  (MonoidRing (..))
import Data.Aeson                 (ToJSON)
import Data.Binary                (Binary)
import Data.Map.Strict            (Map)
import Data.Map.Strict            qualified as Map
import Data.Maybe                 (fromMaybe)
import Data.MemoTrie              (memo)
import Data.MultiSet              (MultiSet)
import Data.MultiSet              qualified as MultiSet
import Data.Ord                   (Down (..), comparing)
import Data.Ratio                 (numerator)
import Data.Sequence              qualified as Seq
import Data.Set                   qualified as Set
import Data.Store                 (Store)
import GHC.Generics               (Generic)
import Hyperion                   (Static (..))
import Math.SparseReduce          (sparseReduce)
import SparseRREF.SparseMatrix    (RrefOptions)

----------- The equations of a level -----------

-- | One dynamical equation, named before it is computed: the supersymmetry
-- equation of a spinor trace, or the gauge equation of a singlet operator.
-- 'dynamicalEquationUnNormalized' computes it.
data DynamicalEquation
  = SusyEquation TrSpinor
  | GaugeEquation Op
  deriving (Eq, Ord, Show, Generic, Binary, ToJSON)

-- | The dynamical equations of a level: the supersymmetry equations of the
-- spinor traces half a level down and the gauge equations of the singlet
-- operators three levels down, in both cases for the operators on one
-- string out of each family of strings that are rotations or reversals of
-- one another (the string's dihedral orbit, 'BFSS.Op.StringDihedralOrbit').
--
-- One string per family is enough. An operator and its hermitian conjugate
-- give the same equation: the conjugate equation is the same relation once
-- every trace is written for the smaller of itself and its conjugate, which
-- 'BFSS.Tr.canonicalizeHermitian' does. An operator and its rotation give
-- equations that differ by cyclicity relations, which the kinematic
-- solution has already imposed. Reversing or rotating the string of an
-- operator does exactly that to the operator, up to terms of lower level
-- whose equations are already in the solution. For the gauge equations a
-- test (@DynamicalSolutionSpec@) checks this at low levels: the solution is
-- that of the gauge equations of every string, and every equation left out
-- reduces to zero.
--
-- Pairing operators within a string as well (an operator with its
-- conjugate, when the reversed string is a rotation of the string) is also
-- valid, but telling which operators pair requires linear algebra in the
-- space of all operators on the string, because moving the open index
-- around the chain turns one operator into a combination of all of them.
-- That costs more than the equations it saves.
--
-- No equations at odd levels: there every singlet operator is fixed by the
-- kinematic solution (charge conjugation with cyclicity, see
-- "BFSS.KinematicSolution"), so the odd-level equations relate known
-- quantities only, and the top level of an odd-level bound needs no
-- dynamical solve.
dynamicalEquationsAtLevel :: HalfInteger -> [DynamicalEquation]
dynamicalEquationsAtLevel level
  | odd (numerator (fromHalfInteger @Rational level)) = []
  | otherwise = susyEquationsAtLevel level <> gaugeEquationsAtLevel level

-- | The supersymmetry equations of a level: every spinor trace half a level
-- down on one string per family.
susyEquationsAtLevel :: HalfInteger -> [DynamicalEquation]
susyEquationsAtLevel level = SusyEquation <$> Set.toList (trSpinorDihedralRepresentativesAtLevel (level - 1/2))

-- | The gauge equations of a level: every singlet operator three levels
-- down on one string per family.
gaugeEquationsAtLevel :: HalfInteger -> [DynamicalEquation]
gaugeEquationsAtLevel level =
  [ GaugeEquation op
  | orbit <- Set.toList (stringDihedralOrbitsAtLevel (level - 3))
  , op <- singletOpsFromLetters orbit.representative ]

-- | The gauge equations of every singlet operator on every string: more
-- than needed, as the reference a test compares 'gaugeEquationsAtLevel' with.
gaugeEquationsOnEveryString :: HalfInteger -> [DynamicalEquation]
gaugeEquationsOnEveryString level = GaugeEquation <$> Set.toList (singletOpsAtLevel (level - 3))

----------- Computing, normalizing and solving -----------

-- | Compute one equation: a relation between canonical correlators, with
-- nothing substituted yet.
dynamicalEquationUnNormalized :: DynamicalEquation -> FreeVect MultiTr Rational
dynamicalEquationUnNormalized = \case
  SusyEquation op  -> FreeVect.mapBasis fromSingleTr $ susyEquation op
  GaugeEquation op -> gaugeEquation op

-- | The dynamical solution of a level: for every single trace the
-- equations determine (the pivots of the row reduction), its expression in
-- the remaining correlators.
newtype DynamicalSolution = MkDynamicalSolution (Map Tr TracePolynomial)
  deriving (Eq, Ord, Show)
  deriving newtype (Binary, Store, Semigroup, Monoid, Static Binary)

-- | The shard of a pivot of a level's solve, by its trace's orbit
-- ("BFSS.Shard"), for the build to write one file per shard. Every pivot
-- of a level's solve is a trace of that level: the equations are written
-- in the free correlators of the lower levels, so a pivot at a lower level
-- would be a relation among them that those levels missed, and this stops
-- rather than file it under a level it does not belong to.
shardOfPivot :: Level -> Tr -> Shard
shardOfPivot level tr
  | trLevel tr /= fromIntegral level =
      error ("shardOfPivot: the level-" <> show level <> " solve pivoted on " <> show tr
             <> " of level " <> show (trLevel tr) <> ", so that level missed a relation")
  | otherwise = case unTr tr of
      MkOp letters _ -> shardOfString letters

substituteDynamicalSolutionMultiTr
  :: DynamicalSolution
  -> MultiTr
  -> TracePolynomial
substituteDynamicalSolutionMultiTr (MkDynamicalSolution solution) = substituteMultiTr solution

-- | The order of the unknowns for the row reduction, largest first: the
-- pivots fall on the correlators that come first. Higher level comes
-- before lower, then fewer fermions before more, more X before fewer, and
-- products of more traces before products of fewer. The last
-- component only fixes an order among the rest. Products, the
-- identity and the scan operators are kept from being eliminated by
-- 'isDynamicalPivot', not by this order.
--
-- The order decides which correlators stay as variables of the SDP, not
-- the bounds.
dynamicalOrderingKey :: MultiTr -> (Down HalfInteger, Int, Down Int, Down Int, Down (MultiSet Op))
dynamicalOrderingKey op =
  ( Down (multiTrLevel op)
  , countTermsLetter Ψ
  , Down (countTermsLetter X)
  , Down traceCount
  , Down terms
  )
  where
    terms = multiTrToOps op
    traceCount = MultiSet.size terms
    countTermsLetter letter = sum $ do
      (op', occ) <- MultiSet.toOccurList terms
      pure $ occ * countOpLetter letter op'
    countOpLetter letter (MkOp fields _) =
      Seq.length $ Seq.filter (== letter) fields

-- | Solve a level's normalized equations by row reduction, with the pivots
-- restricted to single traces other than the scan operators. No equations
-- (an odd level) means nothing to solve; the row reduction is not asked
-- about an empty system.
solveDynamicalEquations
  :: RrefOptions
  -> [Tr]
  -> [FreeVect MultiTr Rational]
  -> DynamicalSolution
solveDynamicalEquations _ _ [] = mempty
solveDynamicalEquations opts scanOps equations =
  MkDynamicalSolution $
  Map.mapKeys dynamicalPivotTr $
  Map.map MkMonoidRing $
  sparseReduce opts dynamicalColumnOrder (isDynamicalPivot scanOps) equations

-- | The column order of the solve: 'dynamicalOrderingKey', the correlators to
-- solve for first.
dynamicalColumnOrder :: MultiTr -> MultiTr -> Ordering
dynamicalColumnOrder = comparing dynamicalOrderingKey

-- | Whether a correlator may be solved for: only a single trace that is not
-- a scan operator.
isDynamicalPivot :: [Tr] -> MultiTr -> Bool
isDynamicalPivot scanOps mtr = case toSingleTr mtr of
  Just tr -> tr `notElem` scanOps
  Nothing -> False

-- | The trace a pivot is: only single traces are pivots.
dynamicalPivotTr :: MultiTr -> Tr
dynamicalPivotTr = fromMaybe (error "dynamicalPivotTr: expected single-trace pivot") . toSingleTr

-- | Write a combination of correlators in terms of the free ones: every
-- trace canonicalized, then the kinematic solution substituted, then the
-- dynamical one. The steps use the mapTerms of "Math.FreeVectRational", which
-- normalizes each coefficient once: nearly all the time of a positivity
-- matrix is spent here.
reduceWithSolutions
  :: KinematicSolution
  -> DynamicalSolution
  -> FreeVect MultiTr Rational
  -> TracePolynomial
reduceWithSolutions kinematicSolution dynamicalSolution =
  MkMonoidRing
  . VectQ.mapTerms (getMonoidRing . substituteDynamicalSolutionMultiTr dynamicalSolution)
  . VectQ.mapTerms (getMonoidRing . substituteKinematicSolutionMultiTr kinematicSolution)
  . VectQ.mapTerms canonicalizeHermitianMultiTr

-- | Step 2 of the module header: one equation computed and written in the
-- free correlators, given the kinematic solution of its level and the
-- dynamical solution three levels down.
dynamicalEquationNormalized
  :: KinematicSolution
 -> DynamicalSolution
 -> DynamicalEquation
 -> FreeVect MultiTr Rational
dynamicalEquationNormalized kinematicSolution dynamicalSolutionLowerLevel =
  getMonoidRing . reduceWithSolutions kinematicSolution dynamicalSolutionLowerLevel . dynamicalEquationUnNormalized


----------- Level by level -----------

-- | The dynamical solution of every level up to the given one, in one
-- process and memoized: for each level, its equations normalized with the
-- kinematic solution of that level and the dynamical solution three levels
-- down, solved, and added to the solution of the level below. (An
-- equation relates correlators whose levels differ by multiples of 3, so the
-- levels fall into three classes that could be solved separately; they are
-- not.)
solveDynamicalEquationsUpToLevel
  :: RrefOptions
  -> HalfInteger
  -> [Tr]
  -> DynamicalSolution
solveDynamicalEquationsUpToLevel = solveDynamicalEquationsUpToLevelWith dynamicalEquationsAtLevel

-- | 'solveDynamicalEquationsUpToLevel' with the list of equations of a level supplied
-- by the caller, so that a test can compare two lists.
solveDynamicalEquationsUpToLevelWith
  :: (HalfInteger -> [DynamicalEquation])
  -> RrefOptions
  -> HalfInteger
  -> [Tr]
  -> DynamicalSolution
solveDynamicalEquationsUpToLevelWith equationsAtLevel opts level scanOps = go level
  where
    go = memo $ \case
      l | l <= 0    -> mempty
        | otherwise ->
          let
            kinematicSolution = kinematicSolutionLevel l
            lowerLevelSolution = go (l-3)
            equations =
              dynamicalEquationNormalized kinematicSolution lowerLevelSolution <$>
              equationsAtLevel l
          in go (l-1) <> solveDynamicalEquations opts scanOps equations

