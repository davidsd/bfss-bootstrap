{-# LANGUAGE DataKinds        #-}
{-# LANGUAGE TypeApplications #-}

-- | Inner products of operators, the entries of the positivity matrices.
-- The inner product of two operators with open SO(9) indices is the
-- expectation value of the trace of one times the hermitian conjugate of
-- the other ('opInnerProductUnNormalized'); for two supersymmetry
-- variations the spinor index of Q is contracted between them as well
-- ('opOpenSpinorInnerProductUnNormalized'). Both extend to combinations of
-- operators with closed traces as coefficients, such as the
-- charge-conjugation sector vectors.
--
-- "Unnormalized" means the result is a combination of correlators as they
-- come out of the trace; the versions without that suffix rewrite it in the
-- free correlators with the kinematic and dynamical solutions
-- ('BFSS.DynamicalSolution.reduceWithSolutions'), which is what the SDP
-- needs. "BFSS.Build.PositiveMatrices" computes the matrices from them.
module BFSS.InnerProduct
  ( opInnerProduct
  , opInnerProductUnNormalized
  , opOpenSpinorInnerProductUnNormalized
  , opExprInnerProduct
  , opExprInnerProductUnNormalized
  , opExprInnerProductByShard
  , opSpinorExprInnerProductByShard
  , joinedLetters
  ) where

import BFSS.Chain                 (contractSites)
import BFSS.DynamicalSolution     (DynamicalSolution, reduceWithSolutions)
import BFSS.KinematicSolution     (KinematicSolution)
import BFSS.Op                    (Letter (..), Op (..), hermitianConjugate)
import BFSS.Susy                  (OpOpenSpinor (..), SpinorExpr)
import BFSS.Tr                    (MultiTr, OpenExpr, TracePolynomial,
                                   multiTrFromOp)
import Bootstrap.Math.FreeVect    (FreeVect, mapBasis, vec, (*^))
import Bootstrap.Math.FreeVect    qualified as FreeVect
import Data.Map.Strict            (Map)
import Data.Map.Strict            qualified as Map
import Data.Sequence              (Seq)
import Data.Sequence              qualified as Seq
import Math.FreeVectUtil          (liftActionFreeVect)

----------- Inner products -----------

-- | The trace of the second operator times the hermitian conjugate of the
-- first, as a single trace with the two chains joined.
opInnerProductUnNormalized :: Op -> Op -> FreeVect MultiTr Rational
opInnerProductUnNormalized o1 (MkOp fields2 chain2) = case hermitianConjugate o1 of
  (MkOp fields1Conj chain1Conj, coeff) ->
    coeff *^ vec (multiTrFromOp (MkOp (fields2 <> fields1Conj) (chain2 <> chain1Conj)))

-- | The inner product of two supersymmetry variations: the chain of the
-- second is joined to the conjugate chain of the first, and the two Q
-- indices, which sit next to each other at the join, are contracted.
opOpenSpinorInnerProductUnNormalized :: OpOpenSpinor -> OpOpenSpinor -> FreeVect MultiTr Rational
opOpenSpinorInnerProductUnNormalized (MkOpOpenSpinor o1) (MkOpOpenSpinor (MkOp fields2 chain2)) =
  case hermitianConjugate o1 of
    (MkOp fields1Conj chain1Conj, coeff) ->
      coeff *^
        mapBasis (multiTrFromOp . MkOp (fields2 <> fields1Conj))
        (contractSites (Seq.length chain2 - 1) (chain2 <> chain1Conj))

opInnerProduct
  :: KinematicSolution
  -> DynamicalSolution
  -> Op
  -> Op
  -> TracePolynomial
opInnerProduct kinematicSolution dynamicalSolution op1 op2 =
  reduceWithSolutions kinematicSolution dynamicalSolution $
  opInnerProductUnNormalized op1 op2

-- | The inner product of two combinations of terms, each a product of
-- closed traces times an open operator (such as the charge-conjugation
-- sector vectors): the inner product of the open operators, with the closed
-- traces of both terms multiplied in as further factors, since at leading
-- order in N they are numbers.
opExprInnerProductUnNormalized
  :: OpenExpr
  -> OpenExpr
  -> FreeVect MultiTr Rational
opExprInnerProductUnNormalized =
  liftActionFreeVect $ \(m1, o1) (m2, o2) ->
    mapBasis ((m1 <> m2) <>) (opInnerProductUnNormalized o1 o2)

-- | The letters of the joined trace of two operators, as
-- 'opInnerProductUnNormalized' forms it: the second operator's letters
-- followed by the first's reversed. A function of the letters alone, so
-- the shard of an inner product's joined trace ("BFSS.Shard") is known
-- before any chain is joined.
joinedLetters :: Op -> Op -> Seq Letter
joinedLetters (MkOp letters1 _) (MkOp letters2 _) = letters2 <> Seq.reverse letters1

-- | 'opExprInnerProductUnNormalized' with its terms sorted by the shard of
-- their joined trace, for the tasks that rewrite one shard at a time
-- ("BFSS.Build.PositiveMatrices"). The caller says which shard, if any, a
-- joined string belongs to ('Nothing' for the levels a task reads whole);
-- the closed traces of the terms are of lower level and never decide the
-- shard.
opExprInnerProductByShard
  :: Ord shard
  => (Seq Letter -> Maybe shard)
  -> OpenExpr
  -> OpenExpr
  -> Map (Maybe shard) (FreeVect MultiTr Rational)
opExprInnerProductByShard shardOf expr1 expr2 = Map.fromListWith (+)
  [ (shardOf (joinedLetters o1 o2), (k1 * k2) *^ mapBasis ((m1 <> m2) <>) (opInnerProductUnNormalized o1 o2))
  | ((m1, o1), k1) <- FreeVect.toList expr1
  , ((m2, o2), k2) <- FreeVect.toList expr2 ]

-- | 'opSpinorExprInnerProductUnNormalized' sorted the same way.
opSpinorExprInnerProductByShard
  :: Ord shard
  => (Seq Letter -> Maybe shard)
  -> SpinorExpr
  -> SpinorExpr
  -> Map (Maybe shard) (FreeVect MultiTr Rational)
opSpinorExprInnerProductByShard shardOf expr1 expr2 = Map.fromListWith (+)
  [ (shardOf (joinedLetters o1 o2), (k1 * k2) *^ mapBasis ((m1 <> m2) <>) (opOpenSpinorInnerProductUnNormalized q1 q2))
  | ((m1, q1@(MkOpOpenSpinor o1)), k1) <- FreeVect.toList expr1
  , ((m2, q2@(MkOpOpenSpinor o2)), k2) <- FreeVect.toList expr2 ]

-- | 'opExprInnerProductUnNormalized' written in the free correlators with
-- the kinematic and dynamical solutions.
opExprInnerProduct
  :: KinematicSolution
  -> DynamicalSolution
  -> OpenExpr
  -> OpenExpr
  -> TracePolynomial
opExprInnerProduct kinematicSolution dynamicalSolution expr1 expr2 =
  reduceWithSolutions kinematicSolution dynamicalSolution $
  opExprInnerProductUnNormalized expr1 expr2
