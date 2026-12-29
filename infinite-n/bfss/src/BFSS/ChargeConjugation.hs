{-# LANGUAGE DataKinds          #-}
{-# LANGUAGE DeriveAnyClass     #-}
{-# LANGUAGE DerivingStrategies #-}
{-# LANGUAGE LambdaCase         #-}

-- | Charge conjugation of the BFSS matrix model.
--
-- Charge conjugation of a U(N) gauge theory sends the group to its complex
-- conjugate and every adjoint field to minus its transpose:
--
-- >  C:  X -> -X^T,   P -> -P^T,   psi -> -psi^T.
--
-- In string language this is worldsheet orientation reversal, the
-- projection that turns the D0-brane theory into its SO(N) and Sp(N)
-- cousins. It preserves the canonical (anti)commutators (both index pairs
-- are swapped, so the deltas come out the same), the Hamiltonian and the
-- SO(9) generators; it sends every supercharge to itself and the gauge
-- generator to minus its transpose, so gauge transformations go to gauge
-- transformations. It is therefore implemented by a unitary that commutes
-- with the Hamiltonian, and the unique ground state is invariant:
-- @<C(O)> = <O>@ for every operator O.
--
-- The opposite sign for the fermions, @psi -> psi^T@, would also do. The two
-- choices differ by fermion parity, the sign @(-1)^(number of fermions)@,
-- which is +1 on every singlet operator, so the relations among singlet
-- correlators are the same either way. On operators with an odd number of
-- fermions the sign of C flips, so the two sectors of a fermionic positivity
-- block trade names. With the sign used here C commutes with Q; with the
-- other it anticommutes.
--
-- On a single trace C reverses the chain of matrix indices but leaves the
-- order in which the operator factors are multiplied alone:
--
-- >  C(tr A_1 A_2 ... A_n) = +- sum (A_1)_{i2 i1} (A_2)_{i3 i2} ... (A_n)_{i1 in}
--
-- is the trace of the reversed operator whose factors stand in the original
-- order. Bringing it back to canonical form (factors multiplied in the order of
-- the matrix chain) means commuting factors past each other, and every X-P
-- commutator or psi-psi anticommutator leaves behind a shorter operator or a
-- product of two traces, exactly as in the cyclicity relations. The sign is
-- @(-1)^(number of letters)@, one -1 per letter. 'normalOrder'
-- does the reordering for any order of the factors, 'chargeConjugate' applies
-- it to the conjugated trace, and 'chargeConjugationEquation' writes the resulting
-- linear relation between correlators in the same form as
-- 'BFSS.Cyclicity.cyclicityEquation'.
--
-- C also acts on the open operators whose inner products form the positivity
-- blocks ('chargeConjugateOpen'). Because C is a unitary symmetry of the
-- ground state, the Gram form satisfies @G(A, B) = G(CA, CB)@, so every
-- block is block diagonal between the C-even combinations @(O + CO)/2@ and
-- the C-odd ones @(O - CO)/2@: the two sectors, named by 'CParity', whose
-- bases 'positivitySectorBases' gives for every block of a level. The
-- coefficients of the corrections in @CO@ are correlators of the middle
-- segments; for operators of level below 7 (bootstrap levels up to 13)
-- those are constants or @<tr X^2>@, so the sectors are linear in the
-- SDP's variables.
module BFSS.ChargeConjugation
  ( chargeConjugate
  , chargeConjugationEquation
  , normalOrder
  , chargeConjugateOpen
  , reverseChainStruct
  , CParity (..)
  , positivitySectorBases
  , adjointSectorBases
  ) where

import BFSS.Chain                 (Chain, Struct, chainWeight, conjugateChain)
import BFSS.ChainCode             (moveThenContractStruct, rotateStruct,
                                   swapSiteFromTo)
import BFSS.Cyclicity             (commutatorConstant)
import BFSS.Level                 (Level, adjointMatrixOpsForLevel,
                                   matrixOpsForLevel)
import BFSS.Op                    (Letter (..), Op (..))
import BFSS.Tr                    (MultiTr, OpenExpr, Tr (MkTr),
                                   canonicalizeHermitian,
                                   canonicalizeHermitianMultiTr, idOp,
                                   multiTrFromOp, opLevel, toSingleTr, trLevel)
import BFSS.Util                  (mapTerms)
import Bootstrap.Math.FreeVect    (FreeVect, mapBasis, vec, (*^))
import Bootstrap.Math.FreeVect    qualified as FreeVect
import Bootstrap.Math.HalfInteger (HalfInteger)
import Data.Aeson                 (FromJSON, ToJSON)
import Data.Binary                (Binary)
import Data.List                  (elemIndex)
import Data.Map.Strict            (Map)
import Data.Map.Strict            qualified as Map
import Data.MemoTrie              (memo)
import Data.Sequence              (Seq)
import Data.Sequence              qualified as Seq
import Data.Store                 (Store)
import GHC.Generics               (Generic)
import Math.Bn.Weight             (Weight)
import Math.FreeVectUtil          (selectIndependent)
import Math.ToMath                (ToMath)

-- | The charge conjugate of a single trace, in canonical form: a combination
-- of products of canonical single traces (the operator reversed, plus the
-- reordering terms).
chargeConjugate :: Op -> FreeVect MultiTr Rational
chargeConjugate (MkOp letters chain) =
  case FreeVect.toList (conjugateChain chain) of
    -- The chain is a fusion path read along the letters in their matrix
    -- order. C reverses that order and leaves the operator factors where
    -- they were, and 'normalOrder' wants the SO(9) structure in the basis of
    -- the order it is given, so the same tensor is first rewritten as a path
    -- read along the reversed string. That is what 'conjugateChain' does:
    -- the sites in the opposite order, each mapped to its dual (vector
    -- weight i to -i; for a spinor the bilinear pairing matrix, a signed
    -- permutation). For a closed chain the result is one basis chain times
    -- a sign, the c below. Hermitian conjugation reverses the matrix order
    -- in the same way, which is why 'BFSS.Op.hermitianConjugate' uses the same
    -- function; the two differ only afterwards, hermitian conjugation
    -- reversing the factors too and C keeping them in the original order,
    -- the permutation [n-1 .. 0] handed to 'normalOrder'. The test
    -- "reversing a singlet chain by adjacent swaps gives the conjugate
    -- chain" checks 'conjugateChain' against 'reverseChainStruct'.
    [(chain', c)] ->
      (letterSign * c) *^ normalOrder (Seq.reverse letters) (vec chain') [n - 1, n - 2 .. 0]
    _ -> error "chargeConjugate: conjugateChain should have exactly one term"
  where
    n = Seq.length letters
    letterSign = if even n then 1 else -1

-- | The charge-conjugation relation of a singlet operator, @tr W - C(tr W)@
-- with both sides in canonical form: the operator and its reversal on the
-- 'Left', the lower-level terms on the 'Right', as in
-- 'BFSS.Cyclicity.cyclicityEquation'. Zero for every operator of one or two letters,
-- whose conjugate is the operator itself.
chargeConjugationEquation :: Op -> FreeVect (Either Tr MultiTr) Rational
chargeConjugationEquation op =
  mapBasis Left (canonicalizeHermitian (MkTr op))
  - mapBasis classify (mapTerms canonicalizeHermitianMultiTr (chargeConjugate op))
  where
    level = opLevel op
    -- The operator and its reversal are unknowns of the operator's orbit; every
    -- other term is of lower level (each contraction drops it by 3) and is a
    -- known once the lower levels are solved, as in
    -- 'BFSS.Cyclicity.cyclicityEquation'.
    classify mtr = case toSingleTr mtr of
      Just tr | trLevel tr == level -> Left tr
      _                             -> Right mtr

-- | The canonical form of a single trace whose matrix indices run along
-- 'letters', with the SO(9) structure attached in that order, while the
-- operator factors are multiplied in the order given: a permutation of the
-- matrix positions @0 .. n-1@, operator-first factor first.
--
-- The factors are sorted one at a time. Once the first @k@ factors follow
-- the matrix chain (positions @c, c+1, ...@ modulo @n@), the factor at
-- position @c+k@ is moved leftwards past the factors between it and them.
-- Before each such pass the chain is re-rooted at the moving factor, so
-- that the letters it passes occupy positions @1 ..@ and the sorted factors
-- sit at the end: then every (anti)commutator term splits the chain into a
-- segment starting at position 1 and a segment ending at the last position,
-- both of which are closed chains rooted where the fusion-path basis expects
-- them, and the two resulting traces are reordered recursively. Passing a
-- fermion with a fermion flips the sign; a product of two traces gets the
-- sign of separating the fermions of one from those of the other.
--
-- For example, C of @tr P^a X^b P^c X^d@ (a, b, c, d are SO(9) indices) has the
-- matrices along @X^d P^c X^b P^a@ and the factors in the order @P^a X^b P^c
-- X^d@, which is the order @[3, 2, 1, 0]@. The first factor is P^a, and X^d
-- follows it in the matrix chain. Moving X^d to the left past P^c leaves
-- @-delta^{cd} tr P^a X^b@, and past X^b nothing. Then P^c moves to
-- the left past X^b, which leaves @+delta^{bc} tr P^a X^d@. In both cases no letter
-- stands between the two, and the inner trace is 1. The result is
--
-- > tr P^a X^d P^c X^b - delta^{cd} tr P^a X^b + delta^{bc} tr P^a X^d.
normalOrder :: Seq Letter -> Struct -> [Int] -> FreeVect MultiTr Rational
normalOrder _ _ [] = vec idOp
normalOrder letters struct order@(first : _)
  | run == n  =
      -- Already the matrix order, read from the operator-first factor.
      let (letters', struct', _) = rotateTo first
      in mapBasis (multiTrFromOp . MkOp letters') struct'
  | otherwise = finalSign *^ normalOrder lettersW structW orderAfter + corrections
  where
    n = Seq.length letters
    -- How many of the first factors already follow the matrix chain.
    run = length $ takeWhile id $ zipWith (\i p -> p == (first + i) `mod` n) [0 ..] order

    -- The same trace with the matrix chain rooted at position r.
    rotateTo r =
      ( Seq.drop r letters <> Seq.take r letters
      , rotateStruct r struct
      , map (\p -> (p - r) `mod` n) order
      )

    -- Root the chain at the next factor to place; the sorted factors are now
    -- the last 'run' positions and the factors to pass are at 1 .. n-run-1.
    (lettersW, structW, orderW) = rotateTo ((first + run) `mod` n)
    mover = Seq.index lettersW 0
    place = case elemIndex 0 orderW of
      Just p  -> p
      Nothing -> error "normalOrder: the order is not a permutation"
    -- The factors the mover passes, nearest first.
    partners = reverse (take (place - run) (drop run orderW))
    orderAfter = take run orderW ++ [0] ++ filter (/= 0) (drop run orderW)

    (finalSign, corrections) = foldl step (1, 0) partners
    step (sign, acc) j =
      ( if mover == Ψ && partner == Ψ then negate sign else sign
      , case commutatorConstant partner mover of
          Nothing    -> acc
          Just coeff -> acc + (coeff * sign) *^ contraction j
      )
      where
        partner = Seq.index lettersW j

    -- The (anti)commutator of the mover with the factor at position j:
    -- their SO(9) indices are contracted (after carrying the mover's site
    -- next to the partner's), and the letters strictly between them form
    -- one trace, the rest the other.
    contraction j =
      mapTerms split (moveThenContractStruct j structW)
      where
        lettersIn  = Seq.take (j - 1) (Seq.drop 1 lettersW)
        lettersOut = Seq.drop (j + 1) lettersW
        rest       = filter (\p -> p /= 0 && p /= j) orderW
        orderIn    = [p - 1 | p <- rest, p < j]
        orderOut   = [p - j - 1 | p <- rest, p > j]
        isFermion p = Seq.index lettersW p == Ψ
        -- Fermions of the outer trace that stand before fermions of the
        -- inner one in the operator order: each pair costs a sign when the
        -- two traces are written one after the other.
        --
        -- The sign is needed for a general order. For the reversed order,
        -- which is the one C needs, it is always +1: there the sorted factors
        -- come first and the others follow in descending order, so every outer
        -- fermion stands before every inner one, and the number of inner
        -- ones is even, since they form a singlet. The two shorter traces have
        -- orders of the same form.
        crossings = length
          [ () | (a, x) <- zip [0 :: Int ..] rest, (b, y) <- zip [0 ..] rest
               , a < b, x > j, y < j, isFermion x, isFermion y ]
        sepSign = if even crossings then 1 else -1
        split ch = case Seq.splitAt (j - 1) ch of
          (chainIn, chainOut)
            | chainWeight chainIn == 0 ->
                sepSign *^ FreeVect.multiplyWith (<>)
                  (normalOrder lettersIn (vec chainIn) orderIn)
                  (normalOrder lettersOut (vec chainOut) orderOut)
          -- The two pieces are not separately singlets: their product has
          -- no expectation value at large N.
          _ -> 0

---------- Open operators ----------

-- | The same SO(9) tensor with its sites listed in the opposite order,
-- expressed in the fusion-path basis of that order: the reversal
-- permutation done as adjacent swaps (recouplings).
reverseChainStruct :: Chain -> Struct
reverseChainStruct chain = reverseSites (Seq.length chain) chain

-- | The same, for the first @n@ sites only; the sites after them keep their
-- places.
reverseSites :: Int -> Chain -> Struct
reverseSites n chain = go (n - 1) (vec chain)
  where
    -- Move the current first site to position k, for k = n-1, n-2, ..., 1.
    go k struct
      | k <= 0    = struct
      | otherwise = go (k - 1) (mapTerms (swapSiteFromTo 0 k) struct)

-- | Charge conjugation of an operator with open SO(9) indices, as the
-- matrix-valued operator @(CO)_{ab} = C(O_{ba})@ (the transpose undoes the
-- reversal of the gauge indices, so that @CO@ carries the same open indices as
-- @O@). The result is a combination of terms @(closed traces, open operator)@:
-- reversing the operator leaves the operator factors in the original order, and
-- every X-P or psi-psi contraction met while restoring canonical order turns
-- the letters between the two into a closed trace (a c-number at large N) and
-- joins the rest into a shorter open operator. The overall sign is
-- @(-1)^(number of letters)@.
--
-- The chain may have sites after the letters' sites: open indices that are
-- not matrix indices, such as the spinor index of a Q that acted on the
-- operator ('BFSS.Susy.OpOpenSpinor'). C acts on the matrix indices only,
-- so those sites keep their places.
chargeConjugateOpen :: Op -> OpenExpr
chargeConjugateOpen (MkOp letters chain) =
  letterSign *^ openNormalOrder (Seq.reverse letters) (reverseSites n chain) [n - 1, n - 2 .. 0] 0
  where
    n = Seq.length letters
    letterSign = if even n then 1 else -1

-- | Canonical form of an open operator whose matrix indices run along 'letters'
-- while the operator factors are multiplied in the given order. The first
-- @sorted@ letters are already in place (matrix and operator positions
-- @0 .. sorted-1@); the chain is kept in the order "unsorted letters' sites,
-- then sorted letters' sites, then any sites after the letters' (open
-- indices that are not matrix indices, which never move)", so that the
-- letters between a contracted pair always form a segment at the root of
-- the chain, where being a singlet is the condition "weight zero at the
-- cut". Each letter, once sorted, has its site moved to the end of the
-- letters' sites, so the final chain order is the matrix order.
--
-- Unlike 'normalOrder', it does not turn the chain, since there is no trace.
-- For example, C of the open operator @P^a X^b P^c@ is, up to its sign, the
-- matrix product @P^c X^b P^a@ with the factors in the order @P^a X^b P^c@,
-- which is the order @[2, 1, 0]@. P^c moves to the left past X^b, which leaves
-- @+delta^{bc} P^a@, and past P^a. Then X^b moves past P^a, which leaves
-- @-delta^{ab} P^c@. The result is
--
-- > P^c X^b P^a + delta^{bc} P^a - delta^{ab} P^c.
openNormalOrder :: Seq Letter -> Struct -> [Int] -> Int -> OpenExpr
openNormalOrder letters struct order sorted
  | sorted == n = mapBasis (\ch -> (idOp, MkOp letters ch)) struct
  | otherwise   = finalSign *^ openNormalOrder letters structSorted orderAfter (sorted + 1) + corrections
  where
    n = Seq.length letters
    mover = Seq.index letters sorted          -- the next letter to place
    place = case elemIndex sorted order of
      Just p  -> p
      Nothing -> error "openNormalOrder: the order is not a permutation"
    partners = reverse (take (place - sorted) (drop sorted order))
    orderAfter = take sorted order ++ [sorted] ++ filter (/= sorted) (drop sorted order)
    -- The mover's site is at chain index 0 (first of the unsorted block);
    -- once the mover is in place it goes to the end of the letters' sites.
    structSorted = mapTerms (swapSiteFromTo 0 (n - 1)) struct

    (finalSign, corrections) = foldl step (1, 0) partners
    step (sign, acc) j =
      ( if mover == Ψ && partner == Ψ then negate sign else sign
      , case commutatorConstant partner mover of
          Nothing    -> acc
          Just coeff -> acc + (coeff * sign) *^ contraction j
      )
      where
        partner = Seq.index letters j

    -- Contract the mover with the letter at matrix position j (> sorted):
    -- the letters strictly between them become a closed trace, the rest
    -- stay an open operator with the same sorted prefix.
    contraction j =
      mapTerms split (moveThenContractStruct jc struct)
      where
        jc = j - sorted                       -- the partner's chain index
        middleLetters = Seq.take (j - sorted - 1) (Seq.drop (sorted + 1) letters)
        restLetters   = Seq.take sorted letters <> Seq.drop (j + 1) letters
        rest          = filter (\p -> p /= sorted && p /= j) order
        middleOrder   = [p - sorted - 1 | p <- rest, sorted < p, p < j]
        restOrder     = [if p < sorted then p else p - (j - sorted + 1) | p <- rest, p < sorted || p > j]
        isFermion p   = Seq.index letters p == Ψ
        inner p       = sorted < p && p < j
        -- As in 'normalOrder', the sign is +1 for the reversed order.
        crossings = length
          [ () | (a, x) <- zip [0 :: Int ..] rest, (b, y) <- zip [0 ..] rest
               , a < b, not (inner x), inner y, isFermion x, isFermion y ]
        sepSign = if even crossings then 1 else -1
        split ch = case Seq.splitAt (jc - 1) ch of
          (middleChain, restChain)
            | chainWeight middleChain == 0 ->
                sepSign *^ FreeVect.multiplyWith (\m (m', op) -> (m <> m', op))
                  (normalOrder middleLetters (vec middleChain) middleOrder)
                  (openNormalOrder restLetters (vec restChain) restOrder sorted)
          _ -> 0

---------- The sectors of a positivity block ----------

-- | The two eigenvalues of charge conjugation: a C-even operator satisfies
-- @C(O) = O@, a C-odd one @C(O) = -O@.
data CParity = Even | Odd
  deriving (Eq, Ord, Show, Generic, Binary, Store, ToJSON, FromJSON, ToMath)

-- | Bases of the C-even and C-odd parts of the space spanned by the given
-- open operators: the projections @(O + C(O))/2@ and @(O - C(O))/2@ of the
-- operators, in the order given, keeping each one whose top-level terms are
-- independent of those already kept. Both sectors together span the same
-- space as the operators (a projection's lower-level terms are operators of the
-- same weight, present in every block, with c-number coefficients), so
-- the sizes of the two bases add up to the number of operators. Selecting by
-- the top-level terms alone keeps every basis vector a single projection.
sectorBases :: [Op] -> Map CParity [OpenExpr]
sectorBases ops = Map.fromList [ (parity, basis parity) | parity <- [Even, Odd] ]
  where
    conjugates = [ (op, chargeConjugateOpen op) | op <- ops ]
    basis parity =
      map snd $
      selectIndependent (\(op, v) -> topLevelPart (opLevel op) v)
        [ (op, (1 / 2 :: Rational) *^ (vec (idOp, op) + sign parity *^ conjugate)) | (op, conjugate) <- conjugates ]
    sign = \case
      Even -> 1
      Odd  -> -1

-- | The terms whose open operator has the given level. For an operator of
-- that level and its charge conjugate, these are the operator and its
-- reversal; the corrections from commuting letters past each other are of
-- lower level. A correction need not have a closed trace: commuting two
-- neighboring letters leaves none.
topLevelPart :: HalfInteger -> OpenExpr -> OpenExpr
topLevelPart level =
  FreeVect.fromMap . Map.filterWithKey (\(_, op) _ -> opLevel op == level) . FreeVect.toMap

-- | For every positivity block of a level (one per SO(9) weight, see
-- 'BFSS.Level.matrixOpsForLevel'), the bases of its C-even and C-odd
-- sectors. Memoized per level.
positivitySectorBases :: Level -> Map (Weight 4) (Map CParity [OpenExpr])
positivitySectorBases = memo (fmap sectorBases . matrixOpsForLevel)

-- | The same for the adjoint positivity blocks of an adjoint gap bound,
-- whose operators are the open operators up to half a level lower
-- ('BFSS.Level.adjointMatrixOpsForLevel'). Their supersymmetry variations
-- inherit the split, since C commutes with Q: the variation of a C-even
-- vector is C-even and that of a C-odd one C-odd, and the Gram form is
-- C-invariant.
adjointSectorBases :: Level -> Map (Weight 4) (Map CParity [OpenExpr])
adjointSectorBases = memo (fmap sectorBases . adjointMatrixOpsForLevel)
