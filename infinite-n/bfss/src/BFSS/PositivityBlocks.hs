{-# LANGUAGE DataKinds           #-}
{-# LANGUAGE LambdaCase          #-}
{-# LANGUAGE OverloadedRecordDot #-}
{-# LANGUAGE PatternSynonyms     #-}

-- | The entries of the positivity blocks, as mathematics: a block's sector
-- vectors (and, for an adjoint block, their supersymmetry variations), the
-- terms of one entry sorted by the shard of their joined trace, the shards
-- an entry touches, and the value of one entry's part from one shard,
-- written in the free correlators. The build ("BFSS.Build.PositiveMatrices")
-- cuts the entries into chunks and reads the solutions; nothing here reads
-- a file.
module BFSS.PositivityBlocks
  ( BlockBasis (..)
  , blockBasis
  , EntryTerms (..)
  , entryTerms
  , BlockShardTable
  , blockShardTable
  , entryShards
  , blockEntry
  , eigenvalueDummyOp
  , fermionBoundBases
  , psiPsiSinglet
  , appendPsiPsi
  ) where

import BFSS.Chain                (Site (..), spinorMetric)
import BFSS.ChainCode            (swapSiteToEnd)
import BFSS.ChargeConjugation    (adjointSectorBases, positivitySectorBases)
import BFSS.DynamicalSolution    (DynamicalSolution, reduceWithSolutions)
import BFSS.InnerProduct         (joinedLetters, opExprInnerProductByShard,
                                  opSpinorExprInnerProductByShard)
import BFSS.KinematicSolution    (KinematicSolution)
import BFSS.Level                (Level)
import BFSS.Op                   (Letter (..), Op (..))
import BFSS.PolySdp              (PositiveMatrixType (..))
import BFSS.Shard                (Shard, topShardOf)
import BFSS.Susy                 (OpOpenSpinor (..), SpinorExpr,
                                  commutatorQExpr)
import BFSS.Tr                   (MultiTr, OpenExpr, Tr, TracePolynomial,
                                  fromSingleTr, idOp, mkTr, multiTrFromOp)
import BFSS.Op                   (openOpsUpToLevel)
import BFSS.Util                 (mapTerms)
import Data.MemoTrie             (memo)
import Bootstrap.Math.FreeVect   (FreeVect)
import Bootstrap.Math.FreeVect   qualified as FreeVect
import Bootstrap.Math.MonoidRing qualified as MonoidRing
import Bootstrap.Math.VectorSpace ((*^))
import Data.Map.Strict           (Map)
import Data.Map.Strict           qualified as Map
import Data.Sequence             (pattern (:|>))
import Data.Sequence             qualified as Seq
import Data.Set                  (Set)
import Data.Set                  qualified as Set
import Data.Vector               qualified as Vector
import Math.Bn.Representation    (Vector (..))
import Math.Bn.Weight            (Weight)

-- | This operator is not an R-symmetry singlet, and so will have vanishing
-- expectation value. We are going to use it as a hack to stand for an
-- undetermined quantity that we will fill in later, namely the adjoint
-- eigenvalue.
eigenvalueDummyOp :: Tr
eigenvalueDummyOp = mkTr (MkOp (Seq.singleton X) (Seq.singleton (VectorSite (MkVector 0))))

-- | The vectors of a block, indexed from 1 as the index pairs are, with
-- what else its entries are inner products of ('entryTerms').
data BlockBasis
  = InnerProductBasis (Vector.Vector OpenExpr)
    -- | The vectors and their supersymmetry variations.
  | AdjointBasis (Vector.Vector OpenExpr) (Vector.Vector SpinorExpr)
    -- | The vectors, and each with the singlet Ψ.Ψ appended
    -- ('appendPsiPsi').
  | FermionBoundBasis (Vector.Vector OpenExpr) (Vector.Vector OpenExpr)

----------- The fermion bound -----------

-- | The operators of the fermion-bound localizing blocks of a level, by
-- SO(9) weight: every open operator of level at most @(l - 3)/2@, as a
-- vector of its own (no charge-conjugation split; see 'fermionBoundEntry').
-- Then every entry of a block, @<A, B Ψ.Ψ>@ included, has level at most l.
fermionBoundBases :: Level -> Map (Weight 4) [OpenExpr]
fermionBoundBases = memo $ \level ->
  if level < 3 then Map.empty else
    Map.filter (not . null) $
      fmap (map (\op -> FreeVect.vec (idOp, op))) (openOpsUpToLevel (fromIntegral (level - 3) / 2))

-- | The SO(9) singlet of two fermions, @Ψ.Ψ@: the letters ΨΨ with the
-- spinor metric as chain. It is a positive multiple @kappa@ of the sum
-- over the sixteen real components, @Σ_a Ψ_a Ψ_a@ (the sign is checked by
-- the value of its trace, which must be positive).
psiPsiSinglet :: Op
psiPsiSinglet = MkOp (Seq.fromList [Ψ, Ψ]) spinorMetric

-- | An open operator times the singlet @Ψ.Ψ@ on its right, @O Ψ.Ψ@: the
-- singlet pair is put at the root of the chain, where it has weight zero,
-- and its two sites are moved to the end, after O's own sites. Moving
-- sites recouples the SO(9) tensor without moving any operator, so there
-- is no fermion sign.
appendPsiPsi :: OpenExpr -> OpenExpr
appendPsiPsi = mapTerms $ \(m, MkOp letters chain) ->
  FreeVect.mapBasis (\ch -> (m, MkOp (letters :|> Ψ :|> Ψ) ch)) $
    mapTerms (swapSiteToEnd 0) (swapSiteToEnd 0 (spinorMetric <> chain))

blockBasis :: Level -> PositiveMatrixType -> BlockBasis
blockBasis level = \case
  InnerProductMatrix weight parity ->
    InnerProductBasis (Vector.fromList (positivitySectorBases level Map.! weight Map.! parity))
  AdjointPositivityMatrix weight parity ->
    let vectors = Vector.fromList (adjointSectorBases level Map.! weight Map.! parity)
    in AdjointBasis vectors (fmap commutatorQExpr vectors)
  FermionBoundMatrix weight ->
    let vectors = Vector.fromList (fermionBoundBases level Map.! weight)
    in FermionBoundBasis vectors (fmap appendPsiPsi vectors)

-- | The unnormalized pieces of an entry, sorted by the shard of their
-- joined trace: for an inner-product block the inner product of the two
-- vectors; for an adjoint block the two pieces of
-- @H/16 - lambda N@, the inner product of the supersymmetry variations and
-- the inner product of the vectors, the latter to be multiplied by the
-- eigenvalue placeholder once rewritten.
data EntryTerms = MkEntryTerms
  { plain  :: Map (Maybe Shard) (FreeVect MultiTr Rational)
  , scaled :: Map (Maybe Shard) (FreeVect MultiTr Rational)
  }

entryTerms :: Level -> BlockBasis -> (Int, Int) -> EntryTerms
entryTerms level basis (i, j) = case basis of
  InnerProductBasis vectors -> MkEntryTerms
    { plain  = opExprInnerProductByShard shardOf (vectors `at` i) (vectors `at` j)
    , scaled = Map.empty }
  AdjointBasis vectors variations -> MkEntryTerms
    { plain  = Map.map ((1 / 16) *^) (opSpinorExprInnerProductByShard shardOf (variations `at` i) (variations `at` j))
    , scaled = Map.map negate (opExprInnerProductByShard shardOf (vectors `at` i) (vectors `at` j)) }
  FermionBoundBasis vectors withPsiPsi -> MkEntryTerms
    { plain  = fermionBoundEntry shardOf (vectors `at` i) (vectors `at` j) (withPsiPsi `at` i) (withPsiPsi `at` j)
    , scaled = Map.empty }
  where
    shardOf = topShardOf level

-- | The vector with an index, counted from 1.
at :: Vector.Vector a -> Int -> a
at vectors i = vectors Vector.! (i - 1)

-- | An entry of a fermion-bound block, by shard:
-- @4 tr(Ψ.Ψ) <A,B> - (<A, B Ψ.Ψ> + <B, A Ψ.Ψ>)/2@.
--
-- Why it is positive. In every state, each real component obeys
-- @Ψ_a Ψ_a <= 4 tr(Ψ_a Ψ_a)@ as an operator on C^N times the Hilbert space
-- (the planar normalization gives @tr(Ψ_a Ψ_a) = (N^2-1)/(2N^2)@ and the
-- operator norm @2 - (3N+1)/(2N^2)@ for SU(N)), so
-- @Σ_a Ψ_a Ψ_a <= 4 tr(Σ_a Ψ_a Ψ_a)@, and @<A, B Ψ.Ψ>@ is @kappa@ times
-- @Σ_a <A Ψ_a, B Ψ_a>@, the Gram form of the vectors @Ψ_a A^dagger |Ω>@
-- (the inner product is @tr(B A^dagger)@, so the Ψ's act last, from the
-- left). The trace of @Ψ.Ψ@ carries the same @kappa@. The two orders of
-- the pair are averaged: the real part of a hermitian positive form is
-- positive, and it equals the form when the moments are real. The block is
-- not split by C: C maps @Ψ A^dagger@ to an operator with the Ψ's on the
-- other side, which is not the same block.
--
-- The operator norm: write @Ψ_a = Σ_A ψ^A T^A@ with @Tr T^A T^B = δ^AB@ and
-- @{ψ^A, ψ^B} = δ^AB/N@. Then @Ψ_a^2 = (C - 2 S.T)/(2N)@, where
-- @C = (N^2-1)/N@ is the Casimir of the fundamental representation and S
-- are the generators of su(N) made of the N^2-1 Majorana modes ψ^A. By a
-- theorem of Kostant those modes form copies of the representation whose
-- highest weight is the Weyl vector ρ. Its product with the fundamental is
-- the sum of the representations with highest weights @ρ + w_i@, with w_i
-- the weights of the fundamental, on which the Casimirs give
-- @S.T = (N + 3 - 4i)/2@ for i = 1..N. The largest value of Ψ_a^2 is at
-- i = N: @(N-1)(4N+1)/(2N^2) = 2 - (3N+1)/(2N^2)@.
fermionBoundEntry
  :: Ord shard
  => (Seq.Seq Letter -> Maybe shard)
  -> OpenExpr -> OpenExpr
  -> OpenExpr -> OpenExpr
  -> Map (Maybe shard) (FreeVect MultiTr Rational)
fermionBoundEntry shardOf v1 v2 w1 w2 = Map.unionsWith (+)
  [ Map.map (4 *^) (opExprInnerProductByShard shardOf (withTrPsiPsi v1) v2)
  , Map.map ((-1 / 2) *^) (opExprInnerProductByShard shardOf v1 w2)
  , Map.map ((-1 / 2) *^) (opExprInnerProductByShard shardOf v2 w1) ]
  where
    withTrPsiPsi = FreeVect.mapBasis (\(m, op) -> (multiTrFromOp psiPsiSinglet <> m, op))

-- | What 'entryShards' needs of a block, worked out once per block: the
-- letter strings of its vectors, and the shard of the joined trace of each
-- pair of those strings. An entry has up to the product of its vectors'
-- terms, but a vector's operators lie on at most a few strings and the
-- whole block's on a few dozen, and the shard depends on the letters alone;
-- so an entry costs a handful of lookups in place of joining every pair of
-- its operators.
data BlockShardTable = MkBlockShardTable
  { strings     :: BlockStrings
  , stringCount :: Int
    -- | The shard of the joined trace of strings @a@ and @b@ at
    -- @a * stringCount + b@, each worked out when first looked up.
  , pairShards  :: Vector.Vector (Maybe Shard)
  }

-- | The letter strings of each vector's open operators, for every vector of
-- the 'BlockBasis', as indices into the block's distinct strings.
data BlockStrings
  = InnerProductStrings (Vector.Vector [Int])
  | AdjointStrings (Vector.Vector [Int]) (Vector.Vector [Int])
  | FermionBoundStrings (Vector.Vector [Int]) (Vector.Vector [Int])

blockShardTable :: Level -> BlockBasis -> BlockShardTable
blockShardTable level basis = MkBlockShardTable
  { strings     = case basis of
      InnerProductBasis vectors ->
        InnerProductStrings (fmap (stringsOf . openOperators) vectors)
      AdjointBasis vectors variations ->
        AdjointStrings (fmap (stringsOf . openOperators) vectors) (fmap (stringsOf . variationOperators) variations)
      FermionBoundBasis vectors withPsiPsi ->
        FermionBoundStrings (fmap (stringsOf . openOperators) vectors) (fmap (stringsOf . openOperators) withPsiPsi)
  , stringCount = count
  , pairShards  = Vector.generate (count * count) $ \k ->
      let (a, b) = k `divMod` count
      in topShardOf level (joinedLetters (representatives Vector.! a) (representatives Vector.! b))
  }
  where
    allOperators = case basis of
      InnerProductBasis vectors            -> concatMap openOperators vectors
      AdjointBasis vectors variations      -> concatMap openOperators vectors <> concatMap variationOperators variations
      FermionBoundBasis vectors withPsiPsi -> concatMap openOperators vectors <> concatMap openOperators withPsiPsi
    -- One operator on each of the block's distinct strings, in the order of
    -- the strings, and each string's place in that order.
    byString = Map.fromList [ (letters, op) | op@(MkOp letters _) <- allOperators ]
    representatives = Vector.fromList (Map.elems byString)
    indices = Map.fromList (zip (Map.keys byString) [0 ..])
    count = Map.size byString
    stringsOf ops = Set.toList (Set.fromList [ indices Map.! letters | MkOp letters _ <- ops ])
    openOperators vector = [ op | ((_, op), _) <- FreeVect.toList vector ]
    variationOperators vector = [ op | ((_, MkOpOpenSpinor op), _) <- FreeVect.toList vector ]

-- | The shards an entry's terms lie in, from the letters alone (no chain is
-- joined and no solution read), for forming the chunks of a block. Each case
-- has the inner products of its case of 'entryTerms': one joined trace per
-- pair of the open operators of two vectors, so one per pair of their
-- strings.
entryShards :: BlockShardTable -> (Int, Int) -> Set (Maybe Shard)
entryShards table (i, j) = Set.fromList $ case table.strings of
  InnerProductStrings vectors            -> shardsOfPairs (vectors `at` i) (vectors `at` j)
  AdjointStrings vectors variations      -> shardsOfPairs (vectors `at` i) (vectors `at` j)
                                         <> shardsOfPairs (variations `at` i) (variations `at` j)
  FermionBoundStrings vectors withPsiPsi -> shardsOfPairs (vectors `at` i) (vectors `at` j)
                                         <> shardsOfPairs (vectors `at` i) (withPsiPsi `at` j)
                                         <> shardsOfPairs (vectors `at` j) (withPsiPsi `at` i)
  where
    shardsOfPairs strings1 strings2 =
      [ table.pairShards Vector.! (a * table.stringCount + b) | a <- strings1, b <- strings2 ]

-- | The part of one entry that one shard contributes ('Nothing': the terms
-- at the levels read whole), written in the free correlators with the
-- given solutions, which must contain that shard and the lower levels.
-- The parts of an entry over all its shards add up to the entry.
blockEntry :: KinematicSolution -> DynamicalSolution -> Level -> BlockBasis -> Maybe Shard -> (Int, Int) -> TracePolynomial
blockEntry kinematic dynamical level basis shard pair =
  rewrite terms.plain + MonoidRing.mapBasis (fromSingleTr eigenvalueDummyOp <>) (rewrite terms.scaled)
  where
    terms = entryTerms level basis pair
    rewrite partsByShard = reduceWithSolutions kinematic dynamical (Map.findWithDefault 0 shard partsByShard)
