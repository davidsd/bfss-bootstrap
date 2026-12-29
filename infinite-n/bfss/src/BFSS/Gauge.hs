{-# LANGUAGE PatternSynonyms #-}

-- | The gauge equations. The ground state is invariant under gauge
-- transformations, so inserting the generator of a gauge transformation
-- into any trace gives an operator with zero expectation value: for every
-- singlet operator W, @<tr (W G)> = 0@ with @G@ the gauge generator, the
-- commutator of X and P plus the fermion bilinear. 'appendGauge' writes
-- @tr (W G)@ as a combination of traces (with the identity term the
-- constraint carries, see there) and 'gaugeEquation' turns it into a relation
-- between correlators, one equation of the dynamical solution
-- ("BFSS.DynamicalSolution").
module BFSS.Gauge
  ( gaugeEquation
  , appendGauge
  ) where

import BFSS.Chain              (spinorMetric, twiceVectorMetric)
import BFSS.Op                 (Letter (..), Op (..))
import BFSS.Tr                 (MultiTr, canonicalizeHermitianMultiTr, multiTrFromOp)
import BFSS.Util               (mapTerms)
import Bootstrap.Math.FreeVect (FreeVect)
import Bootstrap.Math.FreeVect qualified as FreeVect
import Data.Sequence           (pattern (:|>))

-- | @tr (W G)@ for a singlet operator W: the letters X P and P X appended
-- with opposite signs (the commutator), psi psi appended (the fermion
-- bilinear), and W itself with coefficient -1. The last term is the
-- identity part of the gauge constraint; the result has to be a
-- combination of products of traces rather than of single traces because
-- for W the identity it is a multiple of the identity operator, which is
-- treated as a product of no traces.
appendGauge :: Op -> FreeVect MultiTr Rational
appendGauge op@(MkOp fields chain) = FreeVect.fromList
  [ (multiTrFromOp (MkOp (fields :|> X :|> P) (chain <> twiceVectorMetric)), 1/2)
  , (multiTrFromOp (MkOp (fields :|> P :|> X) (chain <> twiceVectorMetric)),-1/2)
  , (multiTrFromOp (MkOp (fields :|> Ψ :|> Ψ) (chain <> spinorMetric)), -1)
  , (multiTrFromOp op, -1)
  ]

-- | The gauge equation of a singlet operator: 'appendGauge' with every trace
-- written for the smaller of itself and its hermitian conjugate
-- ('BFSS.Tr.canonicalizeHermitianMultiTr'), so that the relation is between
-- canonical correlators.
gaugeEquation :: Op -> FreeVect MultiTr Rational
gaugeEquation = mapTerms canonicalizeHermitianMultiTr . appendGauge
