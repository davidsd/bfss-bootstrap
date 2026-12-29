{-# OPTIONS_GHC -fplugin=Hyperion.Static.Plugin #-}
{-# LANGUAGE UndecidableInstances #-}
{-# LANGUAGE FlexibleInstances #-}
{-# LANGUAGE FlexibleContexts #-}
{-# LANGUAGE TypeApplications #-}
{-# LANGUAGE ScopedTypeVariables #-}
{-# LANGUAGE StandaloneDeriving #-}
{-# LANGUAGE ApplicativeDo       #-}
{-# LANGUAGE DataKinds           #-}
{-# LANGUAGE DeriveAnyClass      #-}
{-# LANGUAGE DerivingStrategies  #-}
{-# LANGUAGE OverloadedRecordDot #-}
{-# LANGUAGE OverloadedStrings   #-}
{-# LANGUAGE StaticPointers      #-}
{-# LANGUAGE TypeFamilies        #-}

-- | For a bound on the gap of the adjoint sector with singlet weight: the
-- combinations of the operators whose expectation value vanishes. The
-- positivity block of that sector is conjugated with them.
module BFSS.Build.SingletVev
  ( sectorZeroVevMatrix
  , zeroVevRelationsMatrix
  , scanOpsZeroVevMatrix
  , vevOf
  , SingletOpsZeroVevMatrixKey(..)
  , SingletVevNumThreads(..)
  ) where

import BFSS.Build.DynamicalSolution (DynamicalShardKey,
                                     fetchDynamicalSolutionUpTo)
import BFSS.Build.Estimates         (BuildTask (..))
import BFSS.Build.KinematicSolution (KinematicShardKey,
                                     fetchKinematicSolutionUpTo)
import BFSS.ToRelativePath          (ToRelativePath (..))
import BFSS.ChargeConjugation       (CParity (..), adjointSectorBases)
import BFSS.DynamicalSolution       (DynamicalSolution, reduceWithSolutions)
import BFSS.KinematicSolution       (KinematicSolution)
import BFSS.Level                   (Level, adjointOpsLevel, levelSlug)
import BFSS.Op                      (Op (..))
import BFSS.Tr                      (MultiTr, OpenExpr, Tr, TracePolynomial,
                                     fromSingleTr, idOp, multiTrFromOp,
                                     scanOpsSlug, toSingleTr)
import Bootstrap.Math.FreeVect      (FreeVect, (*^))
import Bootstrap.Math.FreeVect      qualified as FreeVect
import Bootstrap.Math.HalfInteger   (fromHalfInteger)
import Bootstrap.Math.MonoidRing    (MonoidRing (..))
import Bootstrap.Math.MonoidRing    qualified as MonoidRing
import Data.Aeson                   (ToJSON)
import Data.Binary                  (Binary)
import Data.Map.Strict              qualified as Map
import Data.Sequence                qualified as Seq
import Data.Set                     (Set)
import Data.Set                     qualified as Set
import GHC.Generics                 (Generic)
import Hyperion                     (Static (..))
import Hyperion.OsPath              ((<.>), (</>))
import Hyperion.Scheduler           (ComputeValue (..), DepKeys, FetchesKeys,
                                     NumCPUs, ReadValue (..), SaveValue (..),
                                     TaskKey (..), ToFileStatKey, ValueType)
import SparseRREF.Options           (RrefOptions (..), Threads (..))
import SparseRREF.SparseMatrix      (defaultRrefOptions, (<->))
import SparseRREF.SparseMatrix      qualified as SparseMatrix

-- To compute adjoint bounds in the singlet sector, Zechuan Zheng suggested
-- this strategy:
--
-- 1) List all the singlet vectors under half of the given level
-- 2) Take their expectation by substituting the kinematic and dynamical solutions
-- 3) Then use the Reduce function to find the vector linear combinations have
--    zero expectation, due to whatever reason.
--
-- Notice if we are scanning over tr X^2=x2, then X^2-x2 is also an operator
-- with zero expectation.
--
-- We interpret this as follows. Let ops be the vector of color-adjoint
-- operators that go into an adjoint gap matrix. Let N_1 (implemented in
-- zeroVevRelationsMatrix) be a matrix such that N_1 <tr ops> = 0,
-- i.e. N_1 tr ops is a vector of operators with vanishing expectation values.
-- We also form the matrix N_2 (implemented in scanOpsZeroVevMatrix) such that
-- N_2 ops consists of rows of the form o - <tr o>. Finally, we form N by
-- stacking N_1 on top of N_2. We conjugate the usual adjoint positivity matrix
-- with N: M -> N M N^T to get a positivity matrix involving only operators
-- whose <tr o> vanishes.
--
-- With the blocks split by charge conjugation the singlet adjoint block is
-- two blocks, and ops is the basis of one sector: combinations of terms
-- (closed traces, open operator). Only the C-even sector needs N. A C-odd
-- combination has zero expectation value on its own, since <C O> = <O>, and
-- the unit operator and the scan operators, which N_2 needs as basis
-- vectors, are C-even.

monoidRingTerms :: MonoidRing b a -> Set b
monoidRingTerms = Map.keysSet . FreeVect.toMap . getMonoidRing

-- | The expectation value of a combination of (closed traces, open operator)
-- terms as a combination of multi-traces, before reduction: the open operator
-- closed into a trace, the closed factors multiplied in.
vevOf :: OpenExpr -> FreeVect MultiTr Rational
vevOf = FreeVect.mapBasis (\(m, op) -> m <> multiTrFromOp op)

-- | A matrix N_1 with N_1 * vevs = 0 identically: a row basis of the linear
-- combinations of the given expectation values (each reduced with the
-- kinematic and dynamical solutions) that vanish as polynomials in the free
-- correlators.
--
-- For example, when level = 9, there are 12 singlet ops at the corresponding
-- opsLevel=4. When the solutions are empty, this routine returns a 8x12 matrix, so that
-- there are 8 linear combinations with vanishing VEV.
--
-- Here, we should have
-- ceilingHalfInteger = fromInteger . ceiling . fromHalfInteger @Rational
-- kinematicSolution = kinematicSolutionLevel (ceilingHalfInteger opsLevel)
-- dynamicalSolution = solveDynamicalEquationsUpToLevel defaultRrefOptions (ceilingHalfInteger opsLevel) scanOps
zeroVevRelationsMatrix
  :: KinematicSolution
  -> DynamicalSolution
  -> RrefOptions
  -> [FreeVect MultiTr Rational]
  -> SparseMatrix.SparseMatrix Rational
zeroVevRelationsMatrix kinematicSolution dynamicalSolution rrefOpts vevExprs =
  (SparseMatrix.nullSpace rrefOpts coeffMatrix).basis
  where
    vevs :: [TracePolynomial]
    vevs = reduceWithSolutions kinematicSolution dynamicalSolution <$> vevExprs

    vevTerms = Set.toList $ foldMap monoidRingTerms vevs
    vevTermIndices = Map.fromList $ zip vevTerms [0 ..]

    coeffMatrix = SparseMatrix.fromMap
      (length vevTerms)
      (length vevExprs) $
      Map.fromList $ do
        (col, vev) <- zip [0 ..] vevs
        (vevTerm, coeff) <- MonoidRing.toList vev
        pure ((vevTermIndices Map.! vevTerm, col), coeff)

-- | The matrix N_2 of trivial zero-vev relations, one row @o - <tr o> * 1@
-- per scan operator o that is among the block's operators (a scan operator
-- of too high a level for the block is left out), in the
-- coordinates of the given basis. The unit operator and every such scan
-- operator must be a basis vector by itself (a single term with coefficient
-- 1), which they are in the C-even sector of the singlet adjoint block,
-- being invariant under charge conjugation.
scanOpsZeroVevMatrix
  :: [OpenExpr]
  -> [Tr]
  -> SparseMatrix.SparseMatrix TracePolynomial
scanOpsZeroVevMatrix basis scanOps =
  SparseMatrix.fromMap (length present) (length basis) $
  Map.fromList $ do
    (row, (tr, col)) <- zip [0 ..] present
    [ ((row, unitIndex), - MonoidRing.monomial (fromSingleTr tr))
      , ((row, col), 1)
      ]
  where
    present = [ (tr, col) | tr <- scanOps, Just col <- [indexOf ("the scan operator " <> show tr) (\op -> toSingleTr (multiTrFromOp op) == Just tr)] ]
    -- The open operator of a basis vector that is one operator with coefficient
    -- 1.
    singleWord v = case FreeVect.toList v of
      [((m, op), 1)] | m == idOp -> Just op
      _                          -> Nothing
    -- The index of the basis vector that is the wanted operator by itself;
    -- Nothing if the operator occurs in no basis vector at all (it is not one
    -- of the block's operators), an error if it occurs but not by itself.
    indexOf what wanted = case [ i | (i, v) <- zip [0 ..] basis, Just op <- [singleWord v], wanted op ] of
      [i] -> Just i
      []  | not (any (any (\((_, op), _) -> wanted op) . FreeVect.toList) basis) -> Nothing
      is  -> error ("scanOpsZeroVevMatrix: " <> what <> " should be one basis vector by itself, found " <> show (length is))
    unitIndex = case indexOf "the unit operator" (\(MkOp letters _) -> Seq.null letters) of
      Just i  -> i
      Nothing -> error "scanOpsZeroVevMatrix: the unit operator is not among the block's operators"

-- | The matrix N for one sector of the singlet adjoint block: N_1 over N_2.
sectorZeroVevMatrix
  :: KinematicSolution
  -> DynamicalSolution
  -> RrefOptions
  -> [OpenExpr]
  -> [Tr]
  -> SparseMatrix.SparseMatrix TracePolynomial
sectorZeroVevMatrix kinematicSolution dynamicalSolution rrefOpts basis scanOps =
  fmap (*^ 1) (zeroVevRelationsMatrix kinematicSolution dynamicalSolution rrefOpts (map vevOf basis))
  <->
  scanOpsZeroVevMatrix basis scanOps

data SingletOpsZeroVevMatrixKey = MkSingletOpsZeroVevMatrixKey
  { level   :: Level
  , scanOps :: [Tr]
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON, Static Binary, Static TaskKey, ReadValue, SaveValue, ToFileStatKey)

type instance ValueType SingletOpsZeroVevMatrixKey = SparseMatrix.SparseMatrix TracePolynomial

type instance DepKeys SingletOpsZeroVevMatrixKey = '[KinematicShardKey, DynamicalShardKey]

-- | The most threads the task may take.
newtype SingletVevNumThreads = MkSingletVevNumThreads Int
  deriving newtype (Eq, Ord, Show, Binary, ToJSON, Static Binary, Num)

computeSingletOpsZeroVevMatrix
  :: ( FetchesKeys (DepKeys SingletOpsZeroVevMatrixKey) f
     , Applicative f
     )
  => NumCPUs
  -> SingletOpsZeroVevMatrixKey
  -> f (SparseMatrix.SparseMatrix TracePolynomial)
computeSingletOpsZeroVevMatrix numCpus key = do
  let
    opsLevelCeiling = ceiling . fromHalfInteger @Rational $ adjointOpsLevel key.level
    -- The C-even sector of the singlet adjoint block, the only one that
    -- needs the conjugation.
    basis = adjointSectorBases key.level Map.! 0 Map.! Even
    rrefOpts = defaultRrefOptions
      { threads   = NumThreads numCpus
      , verbose   = True
      , printStep = 100
      }
  -- The operators are at half the build's level at most, so the solutions
  -- up to there are the lower levels of the build, read whole: the
  -- join-all helpers are the right tool here.
  kinematicSolution <- fetchKinematicSolutionUpTo opsLevelCeiling
  dynamicalSolution <- fetchDynamicalSolutionUpTo opsLevelCeiling key.scanOps
  pure $
    sectorZeroVevMatrix kinematicSolution dynamicalSolution rrefOpts basis key.scanOps

instance ComputeValue SingletOpsZeroVevMatrixKey where
  computeValue numCpus _ = computeSingletOpsZeroVevMatrix numCpus

instance TaskKey SingletOpsZeroVevMatrixKey where
  type TaskConfig SingletOpsZeroVevMatrixKey = SingletVevNumThreads
  type StatKeyOf SingletOpsZeroVevMatrixKey = BuildTask
  toStatKey _ key = Just (SingletVevMatrix key.level)
  maxThreads _ (MkSingletVevNumThreads numThreads) _ = numThreads
  tag _ = Just "SingletOpsZeroVevMatrix"

instance ToRelativePath SingletOpsZeroVevMatrixKey where
  toRelativePath key =
    "singlet_ops_zero_vev_matrices"
    </> levelSlug key.level
    </> scanOpsSlug key.scanOps
    </> "singlet_ops_zero_vev_matrix"
    <.> "bin"
