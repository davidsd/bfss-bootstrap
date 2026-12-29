{-# LANGUAGE DeriveAnyClass      #-}
{-# LANGUAGE DerivingStrategies  #-}
{-# LANGUAGE LambdaCase          #-}
{-# LANGUAGE NoFieldSelectors    #-}
{-# LANGUAGE OverloadedRecordDot #-}
{-# LANGUAGE PatternSynonyms     #-}

-- | Products of traces packed into 96 bits, the form in which "BFSS.Tr" keeps
-- them: the solutions have millions of them, as keys of maps.
module BFSS.MultiTrBits (module BFSS.MultiTrBits) where

import Data.Store             (Store)
import BFSS.Chain             (Chain, Site (SpinorSite, VectorSite),
                               SiteType (..))
import BFSS.Op                (Letter (..), Op (..), letterSiteType)
import Control.DeepSeq        (NFData)
import Data.Aeson             (FromJSON, FromJSONKey, ToJSON, ToJSONKey)
import Data.Binary            (Binary)
import Data.Foldable          qualified as Foldable
import Data.List              qualified as List
import Data.MultiSet          (MultiSet)
import Data.MultiSet          qualified as MultiSet
import Data.Sequence          (Seq, pattern (:<|), pattern (:|>), pattern Empty)
import Data.Sequence          qualified as Seq
import Data.Word              (Word32, Word64)
import GHC.Generics           (Generic)
import Math.Bn.Representation (Vector (MkVector))
import Math.Bn.Spinor         (Spinor (MkSpinor))

-- | A compact encoding of a multi-trace operator using a Word32 to encode the
-- sequences of Letter's and a Word64 to encode the Chain's. There is room for
-- 16 letters, counting one more for every trace after the first. A longer
-- operator is an error.
data MultiTrBits = MkMultiTrBits
  { stringBits :: {-# UNPACK #-} !Word32
  , chainBits  :: {-# UNPACK #-} !Word64
  } deriving (Eq, Ord, Show, Generic, Binary, Store, ToJSON, FromJSON, ToJSONKey, FromJSONKey, NFData)

-- | We filter out operators with null str's, which correspond to the identity.
encodeMultiTrOps :: MultiSet Op -> MultiTrBits
encodeMultiTrOps terms =
  MkMultiTrBits (encodeStrings strings) (encodeChains chains)
  where
    (strings, chains) = unzip [ (str, ch)
                              | MkOp str ch <- MultiSet.toList terms
                              , not (Seq.null str)
                              ]

-- | Assumes none of the traces are equal to the identity
decodeMultiTrOps :: MultiTrBits -> MultiSet Op
decodeMultiTrOps encoded =
  MultiSet.fromList [MkOp str ch | (str, ch) <- zip strings chains]
  where
    strings = decodeStrings encoded.stringBits
    chains = decodeChains (map (fmap letterSiteType) strings) encoded.chainBits

encodeLetter :: Letter -> Word32
encodeLetter = \case
  P -> 1
  X -> 2
  Ψ -> 3

decodeLetter :: Word32 -> Maybe Letter
decodeLetter = \case
  1 -> Just P
  2 -> Just X
  3 -> Just Ψ
  _ -> Nothing

-- | We encode strings of letters as follows. The letters P,X,Ψ correspond to
-- the base-4 digits 1,2,3, respectively. Sequences are separated by the base-4
-- digit 0. So for example, the sequences [[P,X],[Ψ,Ψ,X],[P]] would become the
-- base-4 number 12033201, which is 25569 in base 10.
--
-- > encodeStrings $ map Seq.fromList [[P,X],[Ψ,Ψ,X],[P]]
-- 25569
encodeStrings :: [Seq Letter] -> Word32
encodeStrings = go 0 Nothing . map Foldable.toList
  where
    go !acc Nothing        []     = acc
    go !acc Nothing        (s:ss) = go (append acc 0) (Just s) ss
    go !acc (Just letters) ss     = case letters of
      []   -> go acc Nothing ss
      l:ls -> go (append acc (encodeLetter l)) (Just ls) ss
    append acc digit
      | acc >= 0x40000000 = tooLong -- 4^15: all 16 places are taken
      | otherwise         = 4 * acc + digit

tooLong :: a
tooLong = error "MultiTrBits: an operator has more than 16 letters and separators"

decodeStrings :: Word32 -> [Seq Letter]
decodeStrings = go [] []
  where
    go seqs letters n = case (decodeLetter (n `mod` 4), letters) of
      (Nothing, []) -> seqs
      (Nothing, _)  ->
        let newSeq = Seq.fromList letters
        in go (newSeq : seqs) [] (n `div` 4)
      (Just l, _)   -> go seqs (l : letters) (n `div` 4)

encodeSite :: Site -> Word64
encodeSite = \case
  VectorSite (MkVector i)
    | i < 0     -> fromIntegral (-i) + 4
    | otherwise -> fromIntegral i
  SpinorSite (MkSpinor i) -> fromIntegral (i - 1)

decodeSite :: SiteType -> Word64 -> Site
decodeSite VectorTy i
  | i > 4     = VectorSite (MkVector (- fromIntegral (i - 4)))
  | otherwise = VectorSite (MkVector (fromIntegral i))
decodeSite SpinorTy i = SpinorSite (MkSpinor (fromIntegral i + 1))

-- | Encode a chain using numbers base 16. A chain [s1,s2,s3] becomes the
-- base-16 number e1 e2 e3, where ei = encodeSite si. Note that encodings of
-- VectorSite and SpinorSite overlap, so to decode we need the list of
-- SiteType's to know how to interpret each base-16 digit.
encodeChains :: [Chain] -> Word64
encodeChains = go 0
  where
    go !acc [] = acc
    go !acc (chain:chains) = case chain of
      Empty         -> go acc chains
      site :<| rest -> go (16 * acc + encodeSite site) (rest : chains)

decodeChains :: [Seq SiteType] -> Word64 -> [Chain]
decodeChains siteTypes = go (List.reverse siteTypes) [] Seq.Empty
  where
    go :: [Seq SiteType] -> [Chain] -> Chain -> Word64 -> [Chain]
    go [] chains _ _                   = chains
    go (Empty:siteSeqs) chains chain n = go siteSeqs (chain : chains) Empty n
    go ((siteSeq :|> ty) : siteSeqs) chains chain n =
      go (siteSeq : siteSeqs) chains (decodeSite ty (n `mod` 16) :<| chain) (n `div` 16)

isSingleStringEncoded :: Word32 -> Bool
isSingleStringEncoded 0 = False
isSingleStringEncoded n = go n
  where
    go k = case k `divMod` 4 of
      (d,0) -> d == 0
      (d,_) -> go d

isSingleTrEncoded :: MultiTrBits -> Bool
isSingleTrEncoded encoded = isSingleStringEncoded encoded.stringBits

-- | Split a numeral into its nonzero chunks in the given base, using 0 digits
-- as separators.
{-# INLINE splitAtZeroDigits #-}
splitAtZeroDigits :: Integral a => a -> a -> [a]
splitAtZeroDigits base = go 0 1 []
  where
    go current _ acc 0
      | current == 0 = acc
      | otherwise = current : acc
    go current place acc n = case n `divMod` base of
      (rest, 0)
        | current == 0 -> go 0 1 acc rest
        | otherwise -> go 0 1 (current : acc) rest
      (rest, digit) -> go (current + digit * place) (base * place) acc rest

splitAtZeroDigits4 :: Word32 -> [Word32]
splitAtZeroDigits4 = splitAtZeroDigits 4

{-# INLINE numDigitsNoZero #-}
numDigitsNoZero :: Integral a => a -> a -> Int
numDigitsNoZero _ 0 = 0
numDigitsNoZero base m = go 0 m
  where
    go !k 0 = k
    go !k n = case n `divMod` base of
      (_, 0)  -> error "numDigitsNoZero: encountered 0 digit"
      (q, _r) -> go (k + 1) q

numBase4DigitsNoZero :: Word32 -> Int
numBase4DigitsNoZero = numDigitsNoZero 4

-- | Chop a base-16 numeral into consecutive chunks with the given digit
-- lengths. Any leftover more-significant digits are ignored.
--
-- For example, if the base-16 digits of @n@ are @d1 d2 d3 d4 d5 ...@ and the
-- lengths are @[2,3,...]@, then the first chunks are the numerals with digits
-- @d1 d2@ and @d3 d4 d5@.
chopHexDigits :: Integral a => [Int] -> a -> [a]
chopHexDigits lengths n = fst $ List.foldl' step ([], n) (reverse lengths)
  where
    step (chunks, rest) len
      | len <= 0 = (0 : chunks, rest)
      | otherwise =
          let basePow = 16 ^ len
              (higher, chunk) = rest `divMod` basePow
          in (chunk : chunks, higher)

-- | Split MultiTrBits representing a multi-trace operator into a list of
-- single-chunk MultiTrBits representing the corresponding single traces.
splitMultiTrBits :: MultiTrBits -> [MultiTrBits]
splitMultiTrBits encoded =
  zipWith MkMultiTrBits stringChunks chainChunks
  where
    stringChunks = splitAtZeroDigits4 encoded.stringBits
    lengths = map numBase4DigitsNoZero stringChunks
    chainChunks = chopHexDigits lengths encoded.chainBits

-- | Join MultiTr bits using a 0-digit separator for the stringBits and no
-- separator for the chainBits.
joinMultiTrBits :: [MultiTrBits] -> MultiTrBits
joinMultiTrBits = List.foldl' step (MkMultiTrBits 0 0)
  where
    step acc chunk =
      MkMultiTrBits
        { stringBits = joinStrings chunkLen acc.stringBits chunk.stringBits
        , chainBits = joinChains chunkLen acc.chainBits chunk.chainBits
        }
      where
        chunkLen = numBase4DigitsNoZero chunk.stringBits

    -- The letters of acc have to move up by chunkLen + 1 places.
    joinStrings chunkLen acc chunk
      | acc > 0 && (chunkLen >= 15 || acc >= 4 ^ (15 - chunkLen)) = tooLong
      | otherwise = acc * (4 ^ (chunkLen + 1)) + chunk

    joinChains chunkLen acc chunk =
      acc * (16 ^ chunkLen) + chunk
