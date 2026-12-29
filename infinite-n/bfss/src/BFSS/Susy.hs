{-# LANGUAGE DataKinds       #-}
{-# LANGUAGE LambdaCase      #-}
{-# LANGUAGE PatternSynonyms #-}

-- | The supersymmetry equations. The supercharge Q annihilates the ground
-- state, so the expectation value of the commutator @[Q, O]@ is zero for
-- every operator O. Q carries a spinor index, so O must carry one too for
-- the commutator to have an expectation value: the operators are the
-- spinor traces, single traces of letters with one free spinor index
-- ('BFSS.Tr.TrSpinor'), and Q's index is contracted with it. 'commutatorQ'
-- computes the commutator for such a trace and 'susyEquation' turns it into a
-- relation between correlators, one equation of the dynamical solution
-- ("BFSS.DynamicalSolution").
--
-- Q also acts on the operators with open SO(9) indices whose inner products
-- form the positivity matrices: 'commutatorQOpen' leaves Q's index open at
-- the end of the chain, and 'commutatorQExpr' applies it to a combination of
-- such operators with closed traces as coefficients.
module BFSS.Susy
  ( commutatorQ
  , commutatorQX
  , commutatorQP
  , commutatorQΨ
  , susyEquation
  , OpOpenSpinor (..)
  , SpinorExpr
  , commutatorQOpen
  , commutatorQExpr
  ) where

import BFSS.Chain              (Site (..), Struct,
                                actGamma2StoSVV, actGamma2VtoSSV, actGammaStoSV,
                                actGammaVtoSS, actSecond, chainWeight,
                                contractSites, siteWeight, swapIntertwiners,
                                swapSites)
import BFSS.ChainCode          (swapSiteToEnd)
import BFSS.Op                 (Letter (..), Op (..))
import BFSS.Tr                 (MultiTr, OpenExpr, Tr (..), TrSpinor (..),
                                canonicalizeHermitian)
import BFSS.Util               (mapTerms)
import Bootstrap.Math.FreeVect (FreeVect, mapBasis, vec, (*^))
import Control.Monad.Writer    (Writer, execWriter, tell)
import Data.MemoTrie           (memo2)
import Data.Monoid             (Sum (..))
import Data.Sequence           (Seq ((:<|)), pattern (:|>), pattern Empty)
import Data.Sequence           qualified as Seq
import Math.Bn.Representation  (Vector (..))
import Math.Bn.Spinor          (Spinor (..))
import Math.Bn.Weight          (Weight)

----------- The commutator with Q -----------

-- The commutator of Q with one letter. Q carries a spinor index, and the
-- result is a short operator (one or two letters) with Q's index as the
-- first site of its chain. The weight @lambda@ is the SO(9) weight of the
-- part of the chain to the right of the letter, which the SO(9) algebra of
-- 'BFSS.Chain' needs to express the result in the chain basis.
commutatorQX :: Weight 4 -> Vector 4 -> FreeVect Op Rational
commutatorQX = memo2 $ \lambda v ->
  mapBasis (MkOp (Ψ :<| Empty) . toChain) $
  actGammaVtoSS lambda v
  where
    toChain (s1,s2) = SpinorSite s1 :<| SpinorSite s2 :<| Empty

commutatorQP :: Weight 4 -> Vector 4 -> FreeVect Op Rational
commutatorQP = memo2 $ \lambda v ->
  xPsiTerm lambda v - psiXTerm lambda v
  where
    xPsiTerm lambda v =
      mapBasis (MkOp (X :<| Ψ :<| Empty) . toChain) $
      actSecond lambda swapIntertwiners $
      actGamma2VtoSSV lambda v
      where
        toChain (s1,(v2,s3)) = SpinorSite s1 :<| VectorSite v2 :<| SpinorSite s3 :<| Empty

    psiXTerm lambda v =
      mapBasis (MkOp (Ψ :<| X :<| Empty) . toChain) $
      actGamma2VtoSSV lambda v
      where
        toChain (s1,(s2,v3)) = SpinorSite s1 :<| SpinorSite s2 :<| VectorSite v3 :<| Empty

commutatorQΨ :: Weight 4 -> Spinor 4 -> FreeVect Op Rational
commutatorQΨ = memo2 $ \lambda s ->
  pTerm lambda s + xxTerm lambda s
  where
    pTerm lambda s =
      negate $
      mapBasis (MkOp (P :<| Empty) . toChain) $
      actGammaStoSV lambda s
      where
        toChain (s1,v2) = SpinorSite s1 :<| VectorSite v2 :<| Empty

    xxTerm lambda s =
      mapBasis (MkOp (X :<| X :<| Empty) . toChain) $
      actGamma2StoSVV lambda s
      where
        toChain (s1,(v2,v3)) = SpinorSite s1 :<| VectorSite v2 :<| VectorSite v3 :<| Empty

commutatorQLetter :: Weight 4 -> Letter -> Site -> FreeVect Op Rational
commutatorQLetter lambda letter site = case (letter, site) of
  (X, VectorSite v) -> commutatorQX lambda v
  (P, VectorSite v) -> commutatorQP lambda v
  (Ψ, SpinorSite s) -> commutatorQΨ lambda s
  _                 -> error "Mismatched field and representation"

focusAt :: Int -> Seq a -> (Seq a, a, Seq a)
focusAt i xs = case Seq.splitAt i xs of
  (xsLeft, x :<| xsRight) -> (xsLeft, x, xsRight)
  _                       -> error "focusAt: sequence has unexpected shape"

type TrSum = Sum (FreeVect Tr Rational)

letterFermionSign :: Letter -> Rational
letterFermionSign l = if l == Ψ then (-1) else 1

-- | The commutator of Q with a spinor trace: Q acts on each letter in turn
-- (with the sign of moving it past the fermions before that letter), and
-- Q's index is contracted with the trace's open index. The result is a
-- combination of closed single traces at the level of the spinor trace
-- plus half.
commutatorQ :: TrSpinor -> FreeVect Tr Rational
commutatorQ (MkTrSpinor (MkOp Empty _)) = 0
commutatorQ (MkTrSpinor (MkOp (firstLetter :<| rest) initStruct)) =
  getSum $ execWriter $
  go Empty (0, firstLetter, 1) rest (vec initStruct)
  where
    go :: Seq Letter -> (Int, Letter, Rational) -> Seq Letter -> Struct -> Writer TrSum ()
    go lettersL (i, letter, fermSign) lettersR struct = do
      let
        qCommChain ch =
          let
            -- i+1 is because there is an extra open spinor index at the
            -- beginning of the chain
            (chainL, site, chainR) = focusAt (i+1) ch
            lambda = chainWeight chainL + siteWeight site
            qLetter = commutatorQLetter lambda letter site
            spliceContract (MkOp lettersMid chainMid) =
              mapBasis (MkTr . MkOp (lettersL <> lettersMid <> lettersR)) $
              contractSites i (chainL <> chainMid <> chainR)
          in
            mapTerms spliceContract qLetter
      tell $ Sum $ fermSign *^ mapTerms qCommChain struct
      case lettersR of
        Empty -> pure ()
        letter' :<| lettersR' ->
          go (lettersL :|> letter) (i+1, letter', fermSign * letterFermionSign letter) lettersR' $
          mapTerms (swapSites i) struct

susyEquation :: TrSpinor -> FreeVect Tr Rational
susyEquation trSpinor =
  mapTerms canonicalizeHermitian $ commutatorQ trSpinor

-- | An operator with open SO(9) indices and, as the last site of its chain,
-- the spinor index of a Q that acted on it.
newtype OpOpenSpinor = MkOpOpenSpinor Op
  deriving (Eq, Ord, Show)

-- | A sum of products of closed traces times one such operator: the
-- supersymmetry variation of a vector of a positivity block.
type SpinorExpr = FreeVect (MultiTr, OpOpenSpinor) Rational

-- | The commutator of Q with an operator that has open SO(9) indices (one
-- whose inner products form a positivity matrix). Q's index is moved to the
-- end of the chain, where 'BFSS.InnerProduct' contracts it with the Q index
-- of the other operator.
commutatorQOpen :: Op -> FreeVect OpOpenSpinor Rational
commutatorQOpen (MkOp Empty _) = 0
commutatorQOpen (MkOp (firstLetter :<| rest) chain) =
  getSum $ execWriter $
  go Empty (0, firstLetter, 1) rest
  where
    go :: Seq Letter -> (Int, Letter, Rational) -> Seq Letter -> Writer (Sum (FreeVect OpOpenSpinor Rational)) ()
    go lettersL (i, letter, fermSign) lettersR = do
      let
        -- Note that this is different from commutatorQ because here we do
        -- not assume that there is an extra open spinor index at the
        -- beginning of the chain.
        (chainL, site, chainR) = focusAt i chain
        lambda = chainWeight chainL + siteWeight site
        qLetter = commutatorQLetter lambda letter site
        -- After the commutator with Q, the i-th site is now an open spinor
        -- index. We would like to send it to the end of the chain, so we
        -- use swapSiteToEnd i.
        spliceSwapToEnd (MkOp lettersMid chainMid) =
          mapBasis (MkOpOpenSpinor . MkOp (lettersL <> lettersMid <> lettersR)) $
          swapSiteToEnd i (chainL <> chainMid <> chainR)
      tell $ Sum $ fermSign *^ mapTerms spliceSwapToEnd qLetter
      case lettersR of
        Empty -> pure ()
        letter' :<| lettersR' ->
          go (lettersL :|> letter) (i+1, letter', fermSign * letterFermionSign letter) lettersR'


----------- Supersymmetry variations of open operators -----------

-- | The commutator of Q with a combination of terms, each a product of
-- closed traces times an open operator (for instance a charge-conjugation
-- sector vector of an adjoint block, 'BFSS.ChargeConjugation'): Q acts on
-- the open operator alone and the closed traces stay as they are.
--
-- Why that is enough. Acting on a term @m O@, with @m@ the closed traces
-- and @O@ the open operator, Q gives @(Q m) O + m (Q O)@. The first part
-- contributes nothing to any inner product at leading order in N: it
-- carries a single trace with one free spinor index, whose expectation
-- value is zero (the ground state is SO(9) invariant and Q annihilates it),
-- and at leading order every product of traces has the expectation value of
-- the product of its factors, whichever other trace that index is
-- contracted with. So only @m (Q O)@ survives, and that is what this
-- returns.
commutatorQExpr :: OpenExpr -> SpinorExpr
commutatorQExpr = mapTerms (\(m, op) -> mapBasis (\qOp -> (m, qOp)) (commutatorQOpen op))
