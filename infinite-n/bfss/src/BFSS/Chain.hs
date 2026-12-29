{-# LANGUAGE DataKinds            #-}
{-# LANGUAGE DeriveAnyClass       #-}
{-# LANGUAGE DerivingStrategies   #-}
{-# LANGUAGE LambdaCase           #-}
{-# LANGUAGE NoFieldSelectors     #-}
{-# LANGUAGE PatternSynonyms      #-}
{-# LANGUAGE TupleSections        #-}
{-# LANGUAGE TypeFamilies         #-}
{-# LANGUAGE UndecidableInstances #-}

-- | A Chain is a composition of intertwiners for B4 (i.e. SO(9)). Each
-- intertwiner is a 'Site', which for simplicity we restrict to be either a
-- vector or a spinor intertwiner. Chains admit simple operations like swapping
-- sites, and acting on sites with combinations of Gamma matrices.
--
-- The chains are a basis of the tensors with one vector or spinor index for
-- each site. A chain is a path of weights: it starts at zero, and each site
-- adds its own weight, that of a basis vector of the vector or the spinor
-- representation. The sum after each site is the highest weight of the irrep
-- that the indices so far are combined into. So a chain is admissible if every
-- one of these sums is dominant, with one more condition: a vector site of
-- weight zero may stand only where the last component of the sum is not
-- zero ('isAdmissibleChainPart'). A chain that ends at zero is closed: its
-- tensor is invariant. Any other is open, and its tensor is in the irrep of
-- its last weight.
module BFSS.Chain
  ( Chain
  , Site (..)
  , SiteType (..)
  , Struct
  , HasGamma(..)
  , actGamma2StoSVV
  , actGamma2VtoSSV
  , actGammaStoSV
  , actGammaVtoSS
  , actSecond
  , admissibleClosedChains
  , countAdmissibleClosedChains
  , admissibleOpenChainsList
  , admissibleOpenChainsMap
  , chainWeight
  , conjugateChain
  , contractSites
  , evalAtWeight
  , isAdmissibleChainPart
  , siteWeight
  , swapIntertwiners
  , swapSites
  , computeSwapSitePair
  , computeContractSitePair
  , swapSitesSymbolic
  , traceChain
  , repDimensionFromChainProjector
  , twiceVectorMetric
  , spinorMetric
  ) where

import BFSS.Util               (mapTerms)
import Bootstrap.Math.FreeVect (FreeVect, mapBasis, mapCoeffs, vec, (*^))
import Bootstrap.Math.FreeVect qualified as FreeVect
import Control.Arrow           (second)
import Control.Monad           (guard)
import Data.Aeson              (FromJSON, ToJSON)
import Data.Bifunctor          (bimap)
import Data.Foldable           qualified as Foldable
import Data.Binary             (Binary)
import Data.Map.Strict         (Map)
import Data.Map.Strict         qualified as Map
import Data.Maybe              (fromMaybe)
import Data.MemoTrie           (HasTrie (..), memo, memo2)
import Data.Sequence           (Seq ((:<|)), pattern (:|>), pattern Empty)
import Data.Sequence           qualified as Seq
import Data.Vector             qualified as DV
import GHC.Generics            (Generic)
import GHC.TypeNats            (KnownNat)
import Linear.V                (V)
import Linear.V                qualified as LV
import Math.Bn.Fusion          (HasFusion (..))
import Math.Bn.Representation  (HasBasis (basis), Vector (..), conjugateVector,
                                dotVector, type (⊗) ((:⊗)))
import Math.Bn.Spinor          (Spinor (..), conjugateSpinor, dotSpinor,
                                gammaStoSV, gammaVtoSS)
import Math.Bn.Weight          (HasWeight (..), Weight, isDominantWeight,
                                toNaturalBasis)
import Math.FreeVectUtil       (liftActionFreeVect)
import Math.MultiRational      (MultiRational, constMultiRational,
                                evalMultiRational)

data Site
  = VectorSite (Vector 4)
  | SpinorSite (Spinor 4)
  deriving (Eq, Ord, Generic, Binary, ToJSON, FromJSON)

instance Show Site where
  show = \case
    VectorSite v    -> show v
    SpinorSite s -> show s

siteToKey :: Site -> Either (Vector 4) (Spinor 4)
siteToKey (VectorSite v) = Left v
siteToKey (SpinorSite s) = Right s

siteFromKey :: Either (Vector 4) (Spinor 4) -> Site
siteFromKey (Left v)  = VectorSite v
siteFromKey (Right s) = SpinorSite s

instance HasTrie Site where
  newtype (Site :->: a) = SiteTrie ((Either (Vector 4) (Spinor 4)) :->: a)
  trie f = SiteTrie (trie (f . siteFromKey))
  untrie (SiteTrie t) = untrie t . siteToKey
  enumerate (SiteTrie t) =
    [ (siteFromKey k, a) | (k, a) <- enumerate t ]

siteWeight :: Site -> Weight 4
siteWeight (VectorSite v) = weight v
siteWeight (SpinorSite s) = weight s

class Ord (r 4) => ToSite r where
  toSite :: r 4 -> Site

instance ToSite Spinor where
  toSite = SpinorSite

instance ToSite Vector where
  toSite = VectorSite

evalAtWeight :: KnownNat n => Weight n -> MultiRational n -> Rational
evalAtWeight lambda r = fromMaybe (error "evalAtWeight: unexpected pole") $ evalMultiRational r (toNaturalBasis lambda)

swapSitesSymbolic :: (Site, Site) -> FreeVect (Site, Site) (MultiRational 4)
swapSitesSymbolic = \case
  (VectorSite w, VectorSite v) ->
     mapBasis (bimap VectorSite VectorSite) $ swapIntertwinersSymbolic (w, v)
  (VectorSite w, SpinorSite v) ->
     mapBasis (bimap SpinorSite VectorSite) $ swapIntertwinersSymbolic (w, v)
  (SpinorSite w, VectorSite v) ->
     mapBasis (bimap VectorSite SpinorSite) $ swapIntertwinersSymbolic (w, v)
  (SpinorSite w, SpinorSite v) ->
     mapBasis (bimap SpinorSite SpinorSite) $ swapIntertwinersSymbolic (w, v)

lastElt :: V n a -> a
lastElt = DV.last . LV.toVector

isAdmissibleSite :: Weight 4 -> Site -> Bool
isAdmissibleSite lambda (VectorSite v) =
  not (weight v == 0 && lastElt (toNaturalBasis lambda) == 0)
isAdmissibleSite _ _ = True

type Chain = Seq Site

twiceVectorMetric :: Chain
twiceVectorMetric = VectorSite <$> Seq.fromList [MkVector 1, MkVector (-1)]

spinorMetric :: Chain
spinorMetric = SpinorSite <$> Seq.fromList [MkSpinor 6, MkSpinor 1]

isAdmissibleChainPart :: Weight 4 -> Chain -> Bool
isAdmissibleChainPart lambda Empty = isDominantWeight lambda
isAdmissibleChainPart lambda (sites :|> site) =
  let
    lambdaLeft = lambda - siteWeight site
  in
    isAdmissibleSite lambda site &&
    isDominantWeight lambdaLeft &&
    isAdmissibleChainPart lambdaLeft sites

-- | The recoupling of two adjacent sites whose combined weight is @lambda@:
-- the same tensor with the sites in the other order, as a combination of
-- site pairs. Memoized on the weight and the pair. ("BFSS.ChainCode" keeps
-- its own table of the same numbers, keyed by integer codes, for the site
-- moves that ask for them millions of times.)
swapSitePair :: Weight 4 -> (Site, Site) -> FreeVect (Site, Site) Rational
swapSitePair = memo2 computeSwapSitePair

-- | 'swapSitePair' without the memory.
computeSwapSitePair :: Weight 4 -> (Site, Site) -> FreeVect (Site, Site) Rational
computeSwapSitePair lambda sites = FreeVect.fromList $ do
  (t@(s1, s2), c) <- FreeVect.toList (swapSitesSymbolic sites)
  guard $ isAdmissibleChainPart lambda (s1 :<| s2 :<| Empty)
  pure (t, evalAtWeight lambda c)

chainWeight :: Chain -> Weight 4
chainWeight = Foldable.foldl' (\w site -> w + siteWeight site) 0

data SiteType = VectorTy | SpinorTy
  deriving (Eq, Ord, Show)

admissibleOpenChainsList :: Seq SiteType -> [(Weight 4, Chain)]
admissibleOpenChainsList = go
  where
    go Empty = [(0, Empty)]
    go (tys :|> ty) = do
      (lambdaPrev, sites) <- go tys
      site <- case ty of
        VectorTy -> map VectorSite basis
        SpinorTy -> map SpinorSite basis
      let lambda = lambdaPrev + siteWeight site
      guard $
        isAdmissibleSite lambda site &&
        isDominantWeight lambda
      pure (lambda, sites :|> site)

admissibleOpenChainsMap :: Seq SiteType -> Map (Weight 4) [Chain]
admissibleOpenChainsMap tys = Map.fromListWith (<>) (map (second pure) (admissibleOpenChainsList tys))

splitHalf :: Seq a -> (Seq a, Seq a)
splitHalf s = Seq.splitAt (Seq.length s `div` 2) s

admissibleClosedChains :: Seq SiteType -> [Chain]
admissibleClosedChains tys =
  concatMap snd $
  Map.toList $
  Map.intersectionWith combineChains m1 m2
  where
    (leftTys, rightTys) = splitHalf tys

    m1 = admissibleOpenChainsMap leftTys
    m2 = admissibleOpenChainsMap (Seq.reverse rightTys)
    combineChains chainsLeft chainsRight = do
      cLeft <- chainsLeft
      cRight <- chainsRight
      pure $ cLeft <> conjugateChainTerm cRight

    -- Extracts the single from conjugateChain.
    conjugateChainTerm chain = case FreeVect.toList (conjugateChain chain) of
      [(chain', _)] -> chain'
      _             -> error "Unexpected result from conjugateChain"

-- | How many admissible closed chains a string of site types has, without
-- building them. The chains are a basis of the invariants in the tensor
-- product of the sites' representations, so their number depends only on
-- how many vector sites and how many spinor sites there are, not on the
-- order; it is computed once per such pair ('countClosedChainsOfKinds')
-- and looked up afterwards. The test "ShardSpec" checks the count against
-- 'admissibleClosedChains' on every orbit through level 9, whose strings
-- put the same kinds in many orders.
countAdmissibleClosedChains :: Seq SiteType -> Integer
countAdmissibleClosedChains tys =
  countClosedChainsOfKinds (count VectorTy, count SpinorTy)
  where
    count ty = Seq.length (Seq.filter (== ty) tys)

-- | The count for so many vector sites followed by so many spinor sites. A
-- closed chain is a path through dominant weights from zero back to zero,
-- one site per step, so the count is found by carrying a map from the
-- weight reached to the number of paths reaching it through the sites in
-- turn: the cost is the number of dominant weights met (a few hundred)
-- times the sites of a step, not the number of chains (millions at level
-- 13). The step keeps exactly the sites 'admissibleOpenChainsList' keeps.
-- Memoized on the pair of counts.
countClosedChainsOfKinds :: (Int, Int) -> Integer
countClosedChainsOfKinds = memo $ \(vectors, spinors) ->
  Map.findWithDefault 0 0 $
  Foldable.foldl' step (Map.singleton 0 1) (replicate vectors VectorTy <> replicate spinors SpinorTy)
  where
    step counts ty = Map.fromListWith (+)
      [ (lambda, n)
      | (lambdaPrev, n) <- Map.toList counts
      , site <- case ty of
          VectorTy -> map VectorSite basis
          SpinorTy -> map SpinorSite basis
      , let lambda = lambdaPrev + siteWeight site
      , isAdmissibleSite lambda site
      , isDominantWeight lambda ]

conjugateSite :: Site -> FreeVect Site Rational
conjugateSite = \case
  VectorSite v    -> vec $ VectorSite (conjugateVector v)
  SpinorSite s -> mapBasis SpinorSite $ conjugateSpinor s

-- | Although this returns a FreeVect, it is guaranteed to have precisely one
-- nonzero term. Hermitian conjugation ('BFSS.Op.hermitianConjugate') and
-- charge conjugation ("BFSS.ChargeConjugation") both reverse a chain like
-- this.
conjugateChain :: Chain -> FreeVect Chain Rational
conjugateChain Empty = vec Empty
conjugateChain (site :<| sites) =
  FreeVect.multiplyWith (:|>)
  (conjugateChain sites)
  (conjugateSite site)

type Struct = FreeVect Chain Rational

-- | Swap site i with site i+1. Note that Chains are zero-indexed.
swapSites :: Int -> Chain -> Struct
swapSites i chain = swapSitesAt (chainWeight (Seq.take (i + 2) chain)) i chain

-- | 'swapSites' given the weight of the chain through site @i+1@, for a
-- caller that knows it already.
swapSitesAt :: Weight 4 -> Int -> Chain -> Struct
swapSitesAt lambda i chain =
  case Seq.splitAt i chain of
    (chainL, site1 :<| site2 :<| chainR) ->
      mapBasis (\(v, w) -> chainL <> (v :<| w :<| chainR)) $
      swapSitePair lambda (site1, site2)
    _ -> error "swapSites: Chain does not have enough sites"

-- | The number two adjacent sites contract to, given the weight of the
-- chain through them. Memoized like 'swapSitePair'.
contractSitePair :: Weight 4 -> (Site, Site) -> Rational
contractSitePair = memo2 computeContractSitePair

-- | 'contractSitePair' without the memory.
computeContractSitePair :: Weight 4 -> (Site, Site) -> Rational
computeContractSitePair lambda = \case
  (VectorSite v1, VectorSite v2) -> sum $ do
    (v1' :⊗ v2', coeff) <- FreeVect.toList $ fuseIntertwinersSymbolic (v1, v2)
    pure $ evalAtWeight lambda coeff * dotVector v1' v2'
  (SpinorSite s1, SpinorSite s2) -> sum $ do
    (s1' :⊗ s2', coeff) <- FreeVect.toList $ fuseIntertwinersSymbolic (s1, s2)
    pure $ evalAtWeight lambda coeff * dotSpinor s1' s2'
  _ -> error "contractSitePair: incompatible representations"

contractSites :: Int -> Chain -> Struct
contractSites i chain =
  case Seq.splitAt i chain of
    (chainL, site1 :<| site2 :<| chainR) ->
      let
        lambda = chainWeight chainL + siteWeight site1 + siteWeight site2
      in
        contractSitePair lambda (site1, site2) *^ vec (chainL <> chainR)
    _ -> error "contractSites: Chain does not have enough sites"

-- This function computes the dimension of the representation associated to a
-- chain by forming a projector from the composition of the chain and its
-- complex conjugate. Below, nProjector has the form N P where P is a projector
-- and N is an a-priori unknown normalization factor. We can compute the trace
-- of the projector as follows:
--
-- tr(P) = tr(NP)/((NP)^2/(NP))
--
-- This should equal the dimension of the corresponding representation. Here, we
-- divide the chains (NP)^2/(NP) by checking that they are proportional to each
-- other and dividing their coefficients if so. We return Nothing if not.
repDimensionFromChainProjector :: Chain -> Maybe Rational
repDimensionFromChainProjector chain =
  fmap (trnProjector /) (divideStructs nProjectorSq nProjector)
  where

    nProjector = mapBasis (chain <>) (conjugateChain chain)
    nProjectorSq = liftActionFreeVect projectorProduct nProjector nProjector
    trnProjector = FreeVect.applyFunctional traceChain nProjector

    divideStructs struct1 struct2
      | [(ch1, coeff1)] <- FreeVect.toList struct1
      , [(ch2, coeff2)] <- FreeVect.toList struct2
      , ch1 == ch2
      = Just (coeff1/coeff2)
      | otherwise = Nothing

projectorProduct :: Chain -> Chain -> Struct
projectorProduct ch1 ch2 =
  iterate (mapTerms contractMidSites) (vec (ch1 <> ch2)) !! (Seq.length ch1 `div` 2)
  where
    contractMidSites ch =
      contractSites (Seq.length ch `div` 2 - 1) ch

contractChainEnds :: Chain -> Struct
contractChainEnds Empty = vec Empty
contractChainEnds ch =
  mapTerms (contractSites 0) $
  Foldable.foldl' (\struct i -> mapTerms (swapSites i) struct) (vec ch) [n - 2, n - 3 .. 1]
  where
    -- The last site carried to position 1 by adjacent swaps.
    n = Seq.length ch

traceChain :: Chain -> Rational
traceChain Empty = 1
traceChain ch =
  FreeVect.applyFunctional traceChain $
  contractChainEnds ch


----------- Gamma action on intertwiners -----------

actGammaVtoSSImpl :: forall n . HasFusion Spinor Spinor n => Vector n -> FreeVect (Spinor n, Spinor n) (MultiRational n)
actGammaVtoSSImpl v =
  mapTerms unfuseIntertwinersSymbolic $
  mapCoeffs constMultiRational $
  gammaVtoSS v

actGammaStoSVImpl :: forall n . HasFusion Spinor Vector n => Spinor n -> FreeVect (Spinor n, Vector n) (MultiRational n)
actGammaStoSVImpl s =
  mapTerms unfuseIntertwinersSymbolic $
  mapCoeffs constMultiRational $
  gammaStoSV s

class (HasFusion Spinor Spinor n, HasFusion Spinor Vector n) => HasGamma n where
  actGammaVtoSSSymbolic :: Vector n -> FreeVect (Spinor n, Spinor n) (MultiRational n)
  actGammaVtoSSSymbolic = memo actGammaVtoSSImpl

  actGammaStoSVSymbolic :: Spinor n -> FreeVect (Spinor n, Vector n) (MultiRational n)
  actGammaStoSVSymbolic = memo actGammaStoSVImpl

instance HasGamma 1
instance HasGamma 2
instance HasGamma 3
instance HasGamma 4

evalAdmissible
  :: (ToSite r1, ToSite r2)
  => Weight 4
  -> FreeVect (r1 4, r2 4) (MultiRational 4)
  -> FreeVect (r1 4, r2 4) Rational
evalAdmissible lambda expr = FreeVect.fromList $ do
  (vs@(v1,v2), c) <- FreeVect.toList expr
  guard $ isAdmissibleChainPart lambda (toSite v1 :<| toSite v2 :<| Empty)
  pure (vs, evalAtWeight lambda c)

actGammaVtoSS :: Weight 4 -> Vector 4 -> FreeVect (Spinor 4, Spinor 4) Rational
actGammaVtoSS lambda = evalAdmissible lambda . actGammaVtoSSSymbolic

actGammaStoSV :: Weight 4 -> Spinor 4 -> FreeVect (Spinor 4, Vector 4) Rational
actGammaStoSV lambda = evalAdmissible lambda . actGammaStoSVSymbolic

swapIntertwiners :: (ToSite r1, ToSite r2, HasFusion r1 r2 4) => Weight 4 -> (r1 4, r2 4) -> FreeVect (r2 4, r1 4) Rational
swapIntertwiners lambda = evalAdmissible lambda . swapIntertwinersSymbolic

actSecond
  :: (Ord u, Ord v')
  => Weight n
  -> (Weight n -> v -> FreeVect v' Rational)
  -> FreeVect (u,v) Rational -> FreeVect (u,v') Rational
actSecond lambda f = mapTerms (\(u,v) -> mapBasis (u,) (f lambda v))

actFirst
  :: (Ord u', Ord (v n), HasWeight v n)
  => Weight n
  -> (Weight n -> u -> FreeVect u' Rational)
  -> FreeVect (u, v n) Rational
  -> FreeVect (u', v n) Rational
actFirst lambda f = mapTerms (\(u,v) -> mapBasis (,v) (f (lambda - weight v) u))

assocRight :: ((u,v),w) -> (u,(v,w))
assocRight ((u,v),w) = (u,(v,w))

actGamma2StoSVV
  :: Weight 4
  -> Spinor 4
  -> FreeVect (Spinor 4, (Vector 4, Vector 4)) Rational
actGamma2StoSVV lambda spinor =
  actSecond lambda antisymVV $
  mapBasis assocRight $
  actFirst lambda actGammaStoSV $
  actGammaStoSV lambda spinor
  where
    antisymVV lam x = (1/2) *^ (vec x - swapIntertwiners lam x)

actGamma2VtoSSV
  :: Weight 4
  -> Vector 4
  -> FreeVect (Spinor 4, (Spinor 4, Vector 4)) Rational
actGamma2VtoSSV lambda v = (1/2) *^ (firstTerm - secondTerm)
  where
    gamma_v = actGammaVtoSS lambda v
    firstTerm = actSecond lambda actGammaStoSV gamma_v
    secondTerm =
      actSecond lambda swapIntertwiners .
      mapBasis assocRight .
      actFirst lambda actGammaStoSV $
      gamma_v
