{-# LANGUAGE DataKinds          #-}
{-# LANGUAGE DerivingStrategies #-}
{-# LANGUAGE LambdaCase         #-}
{-# LANGUAGE PatternSynonyms    #-}
{-# LANGUAGE TypeOperators      #-}

-- | Chains and weights as integers, and the site moves built on them.
--
-- The normal ordering behind the charge-conjugation relation
-- ("BFSS.ChargeConjugation") moves sites along chains millions of times per
-- operator: it re-roots the chain before each pass and carries a site next
-- to each partner it contracts with. Every step is an adjacent swap, and
-- every swap a recoupling of two sites given the weight of the chain through
-- them. Done on chains as sequences these moves were the whole cost of the
-- relation; this module does them on integers.
--
-- * A chain is one integer, six bits per site ('ChainCode'), and a
--   combination of chains a map from these integers to coefficients, so
--   merging like terms compares integers rather than sequences.
--
-- * A weight is one machine integer ('WeightCode') whose sum is the code of
--   the sum of the weights, so the weight through a position of a chain is
--   a sum of table entries.
--
-- * The recoupling of a pair of sites at a weight, and the number two sites
--   contract to, are computed once and kept in a table keyed by the codes
--   ("BFSS.Memo").
--
-- The operations exported take and return chains as sequences and give
-- exactly what the same moves by 'BFSS.Chain.swapSites' and
-- 'BFSS.Chain.contractSites' give (test "ChainCodeSpec").
module BFSS.ChainCode
  ( -- * Weights as integers
    WeightCode
  , encodeWeight
  , decodeWeight
    -- * Chains as integers
  , ChainCode
  , encodeChain
  , decodeChain
    -- * Site moves
  , swapSiteFromTo
  , swapSiteToEnd
  , rotateStruct
  , moveThenContractStruct
  ) where

import BFSS.Chain              (Chain, Site (..), Struct,
                                computeContractSitePair, computeSwapSitePair,
                                siteWeight)
import BFSS.Memo               (MemoTable, memoWith, newMemoTable)
import Bootstrap.Math.FreeVect (FreeVect)
import Bootstrap.Math.FreeVect qualified as FreeVect
import Bootstrap.Math.Linear   qualified as Lin
import Data.Bits               (bit, complement, shiftL, shiftR, (.&.), (.|.))
import Data.Foldable           qualified as Foldable
import Data.Map.Strict         (Map)
import Data.Map.Strict         qualified as Map
import Data.Maybe              (fromMaybe)
import Data.Ratio              (denominator, numerator)
import Data.Sequence           qualified as Seq
import Data.Vector             qualified as DV
import Math.Bn.Representation  (HasBasis (basis), Vector (..))
import Math.Bn.Spinor          (Spinor (..))
import Math.Bn.Weight          (Weight (..), toNaturalBasis)
import System.IO.Unsafe        (unsafePerformIO)

---------- Weights as integers ----------

-- | A weight as one machine integer: seven bits per component, holding
-- twice the component as a signed digit (the components are integers or
-- half-integers below 32 in size, chains of up to some thirty letters).
newtype WeightCode = MkWeightCode Int
  deriving stock (Eq, Ord, Show)

-- | The sum of the weights: the digits add without carrying while they stay
-- in range.
instance Semigroup WeightCode where
  MkWeightCode a <> MkWeightCode b = MkWeightCode (a + b)

-- | The zero weight.
instance Monoid WeightCode where
  mempty = MkWeightCode 0

encodeWeight :: Weight 4 -> WeightCode
encodeWeight lambda = MkWeightCode $ Foldable.foldl' (\acc q -> acc * 128 + twice q) 0 (toNaturalBasis lambda)
  where
    twice q
      | abs t >= 64 = error ("encodeWeight: weight entry out of range: " <> show q)
      | otherwise   = fromInteger t
      where t = 2 * numerator q `div` denominator q

-- | The weight with a given code: the inverse of 'encodeWeight'.
decodeWeight :: WeightCode -> Weight 4
decodeWeight (MkWeightCode code) =
  MkWeight $ Lin.fromRawVector $ DV.fromList $ map ((/ 2) . fromIntegral) (digits 4 code)
  where
    -- The k signed digits of a code, most significant first.
    digits :: Int -> Int -> [Int]
    digits 0 _    = []
    digits k c = digits (k - 1) ((c - d) `div` 128) ++ [d]
      where d = (c + 64) `mod` 128 - 64

---------- Sites as small integers ----------

-- | A site as a number below 64: the nine vector sites are 0 to 8, the
-- sixteen spinor sites 17 to 32 (spinor indices start at 1).
encodeSite :: Site -> Int
encodeSite = \case
  VectorSite (MkVector i) -> i + 4
  SpinorSite (MkSpinor i) -> 16 + i

decodeSite :: Int -> Site
decodeSite c
  | c < 16    = VectorSite (MkVector (c - 4))
  | otherwise = SpinorSite (MkSpinor (c - 16))

-- | The code of the weight of each site, by the site's code (zero for the
-- numbers that are no site's).
siteWeightCodeTable :: DV.Vector WeightCode
siteWeightCodeTable = DV.generate 64 (\c -> fromMaybe mempty (lookup c codes))
  where
    codes = [ (encodeSite site, encodeWeight (siteWeight site)) | site <- allSites ]
    allSites = map VectorSite (basis :: [Vector 4]) <> map SpinorSite (basis :: [Spinor 4])

---------- Chains as integers ----------

-- | A chain as one integer, six bits per site, site 0 in the lowest bits.
-- Comparing two chains as sequences converts both to lists first; comparing
-- two integers is one instruction or two.
newtype ChainCode = MkChainCode Integer
  deriving stock (Eq, Ord, Show)

-- | A combination of chains in the integer form.
type CodedStruct = Map ChainCode Rational

siteBits :: Int
siteBits = 6

encodeChain :: Chain -> ChainCode
encodeChain = MkChainCode . Foldable.foldr (\site acc -> (acc `shiftL` siteBits) .|. fromIntegral (encodeSite site)) 0

-- | The chain of @n@ sites with a given code.
decodeChain :: Int -> ChainCode -> Chain
decodeChain n code = Seq.fromFunction n (`siteAt` code)

encodeStruct :: Struct -> CodedStruct
encodeStruct struct = Map.fromList [ (encodeChain chain, c) | (chain, c) <- FreeVect.toList struct ]

decodeStruct :: Int -> CodedStruct -> Struct
decodeStruct n codes = FreeVect.fromMap $ Map.fromList [ (decodeChain n code, c) | (code, c) <- Map.toList codes ]

-- | The number of sites of the chains of a combination, which all belong to
-- the same operator and so have the same length; 'Nothing' for the zero
-- combination.
structLength :: Struct -> Maybe Int
structLength struct = case FreeVect.toList struct of
  []             -> Nothing
  (chain, _) : _ -> Just (Seq.length chain)

-- | The code of the site at position k.
fieldAt :: Int -> ChainCode -> Int
fieldAt k (MkChainCode code) = fromIntegral ((code `shiftR` (siteBits * k)) .&. 63)

siteAt :: Int -> ChainCode -> Site
siteAt k code = decodeSite (fieldAt k code)

-- | The chain with the sites at k and k+1 replaced.
replaceSites :: Int -> (Site, Site) -> ChainCode -> ChainCode
replaceSites k (s1, s2) (MkChainCode code) = MkChainCode $
  (code .&. complement (mask `shiftL` (siteBits * k)))
  .|. (fromIntegral (encodeSite s1 .|. (encodeSite s2 `shiftL` siteBits)) `shiftL` (siteBits * k))
  where
    mask = bit (2 * siteBits) - 1

-- | The chain with the sites at k and k+1 removed.
removeSites :: Int -> ChainCode -> ChainCode
removeSites k (MkChainCode code) = MkChainCode $
  (code .&. (bit (siteBits * k) - 1)) .|. ((code `shiftR` (siteBits * (k + 2))) `shiftL` (siteBits * k))

-- | The code of the weight of a chain through position @k@ (the sites
-- @0 .. k@).
weightCodeThrough :: Int -> ChainCode -> WeightCode
weightCodeThrough k code = mconcat [ siteWeightCodeTable DV.! fieldAt i code | i <- [0 .. k] ]

---------- The recoupling and contraction of a pair, memoized ----------

-- | The recoupling of two adjacent sites whose combined weight has the given
-- code: the same tensor with the sites in the other order, as a combination
-- of site pairs. As 'BFSS.Chain.swapSitePair', but computed once per code
-- and pair and kept in a table; the weight itself is only built on the first
-- call for a code.
swapSitePairCoded :: WeightCode -> (Site, Site) -> FreeVect (Site, Site) Rational
swapSitePairCoded lambdaCode sites =
  memoWith swapSitePairTable (sitePairCode lambdaCode sites) $
  computeSwapSitePair (decodeWeight lambdaCode) sites

swapSitePairTable :: MemoTable (FreeVect (Site, Site) Rational)
swapSitePairTable = unsafePerformIO newMemoTable
{-# NOINLINE swapSitePairTable #-}

-- | The number two adjacent sites contract to, given the code of the weight
-- of the chain through them. As 'BFSS.Chain.contractSitePair', memoized like
-- 'swapSitePairCoded'.
contractSitePairCoded :: WeightCode -> (Site, Site) -> Rational
contractSitePairCoded lambdaCode sites =
  memoWith contractSitePairTable (sitePairCode lambdaCode sites) $
  computeContractSitePair (decodeWeight lambdaCode) sites

contractSitePairTable :: MemoTable Rational
contractSitePairTable = unsafePerformIO newMemoTable
{-# NOINLINE contractSitePairTable #-}

-- | The table key for a weight and a pair of sites, unique since the site
-- codes are below 64.
sitePairCode :: WeightCode -> (Site, Site) -> Int
sitePairCode (MkWeightCode lambdaCode) (s1, s2) = (lambdaCode * 64 + encodeSite s1) * 64 + encodeSite s2

---------- Site moves ----------

-- | Move the site at position @a@ to position @b@ by adjacent swaps: the
-- same tensor in the fusion-path basis of the new order.
swapSiteFromTo :: Int -> Int -> Chain -> Struct
swapSiteFromTo a b chain = decodeStruct (Seq.length chain) (moveOneCoded (Seq.length chain) a b (encodeChain chain))

-- | Move the site at position @i@ to the end.
swapSiteToEnd :: Int -> Chain -> Struct
swapSiteToEnd i chain = swapSiteFromTo i (Seq.length chain - 1) chain

-- | Move the first site to the end @r@ times, for every chain of a
-- combination: the same closed chains rooted @r@ sites further on, in the
-- fusion-path basis of that rooting. The whole combination is converted to
-- integers, rotated, and converted back once, so that like terms merge
-- after every step; rotating term by term loses that merging and is much
-- slower.
rotateStruct :: Int -> Struct -> Struct
rotateStruct 0 struct = struct
rotateStruct r struct = case structLength struct of
  Nothing -> struct
  Just n  -> decodeStruct n (iterate (moveSitesCoded n 0 (n - 1)) (encodeStruct struct) !! r)

-- | Move the first site of every chain of a combination to position @j-1@
-- and contract it with the site at @j@: the chains with those two sites
-- gone, times the contraction's numbers. What the (anti)commutator terms of
-- the normal orderings need.
moveThenContractStruct :: Int -> Struct -> Struct
moveThenContractStruct j struct = case structLength struct of
  Nothing -> struct
  Just n  -> decodeStruct (n - 2) (contractCoded (j - 1) (moveSitesCoded n 0 (j - 1) (encodeStruct struct)))

-- | Move the site at position @a@ of one chain to position @b@ by adjacent
-- swaps. Each swap needs the weight of the chain through the pair it swaps.
-- Rather than summing the sites before the pair every time, which would make
-- the cost of a swap proportional to its position, the weights through
-- every position are taken once from the chain as given, and each swap's
-- weight is read off: a swap changes the two sites but not their combined
-- weight, so moving right the weight through the pair is the original
-- weight through that position; moving left the sites before the pair are
-- still the original ones, and the weight through the pair is the original
-- weight before it plus the weights of the two sites now there, which
-- differ from term to term.
moveOneCoded :: Int -> Int -> Int -> ChainCode -> CodedStruct
moveOneCoded n a b code
  | a == b    = Map.singleton code 1
  | a < b     = goRight a (Map.singleton code 1)
  | otherwise = goLeft a (Map.singleton code 1)
  where
    -- The codes of the weights through every position of the chain as given.
    through = DV.scanl1' (<>) (DV.generate n (\k -> siteWeightCodeTable DV.! fieldAt k code))
    throughOrZero k = if k < 0 then mempty else through DV.! k
    -- Swap (i, i+1), the moving site at i, until it stands at b.
    goRight i codes
      | i >= b    = codes
      | otherwise = goRight (i + 1) (swapAll (const (through DV.! (i + 1))) i codes)
    -- Swap (i-1, i), the moving site at i, until it stands at b.
    goLeft i codes
      | i <= b    = codes
      | otherwise = goLeft (i - 1) (swapAll weightThroughPair (i - 1) codes)
      where
        weightThroughPair c = throughOrZero (i - 2) <> siteWeightCodeTable DV.! fieldAt (i - 1) c <> siteWeightCodeTable DV.! fieldAt i c
    -- Swap the sites at k and k+1 of every chain of the combination, given
    -- how to find the code of the weight through them for a chain.
    swapAll weightOf k codes =
      Map.filter (/= 0) $ Map.fromListWith (+)
        [ (replaceSites k pair c, x * x')
        | (c, x) <- Map.toList codes
        , (pair, x') <- FreeVect.toList (swapSitePairCoded (weightOf c) (siteAt k c, siteAt (k + 1) c)) ]

-- | 'moveOneCoded' for every chain of a combination.
moveSitesCoded :: Int -> Int -> Int -> CodedStruct -> CodedStruct
moveSitesCoded n a b codes =
  Map.filter (/= 0) $ Map.fromListWith (+)
    [ (code', x * x') | (code, x) <- Map.toList codes, (code', x') <- Map.toList (moveOneCoded n a b code) ]

-- | Contract the sites at k and k+1 of every chain of a combination.
contractCoded :: Int -> CodedStruct -> CodedStruct
contractCoded k codes =
  Map.filter (/= 0) $ Map.fromListWith (+)
    [ (removeSites k code, x * contractSitePairCoded (weightCodeThrough (k + 1) code) (siteAt k code, siteAt (k + 1) code))
    | (code, x) <- Map.toList codes ]
