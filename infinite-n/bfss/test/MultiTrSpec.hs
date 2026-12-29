{-# LANGUAGE LambdaCase #-}

module MultiTrSpec
  ( tests
  ) where

import BFSS.Chain             (Chain, Site (SpinorSite, VectorSite))
import BFSS.MultiTrBits       (MultiTrBits (MkMultiTrBits), decodeChains,
                               decodeStrings, encodeChains, encodeMultiTrOps,
                               encodeStrings, joinMultiTrBits,
                               numBase4DigitsNoZero, splitAtZeroDigits4,
                               splitMultiTrBits)
import BFSS.Op                (Letter (..), Op (..), letterSiteType,
                               singletOpsFromLetters)
import BFSS.Tr                (isSingleTr, mkTr, multiTrFromOp, multiTrFromOps,
                               multiTrToOps, multiTrToTerms, scanOpsSlug, trPP,
                               trXX, trXXXX, unTr)
import Control.Exception      (ErrorCall, evaluate, try)
import Control.Monad          (replicateM)
import Data.Foldable          qualified as Foldable
import Data.List              qualified as List
import Data.MultiSet          (MultiSet)
import Data.MultiSet          qualified as MultiSet
import Data.Sequence          (Seq)
import Data.Sequence          qualified as Seq
import Data.Set               qualified as Set
import Data.Word              (Word32)
import Math.Bn.Representation (Vector (MkVector))
import Math.Bn.Spinor         (Spinor (MkSpinor))
import Test.Tasty             (TestTree, testGroup)
import Test.Tasty.HUnit       (assertEqual, testCase)
import Test.Tasty.QuickCheck  (Arbitrary (arbitrary), Gen, Property, chooseInt,
                               elements, forAll, forAllShrink, shrinkList,
                               testProperty, (===))
import Text.Read              (readMaybe)

maxBase4Digits :: Int
maxBase4Digits = 16

genLetter :: Gen Letter
genLetter = elements [P, X, Ψ]

genNonEmptySeqLetter :: Int -> Gen (Seq Letter)
genNonEmptySeqLetter maxLen =
  Seq.fromList <$> do
    len <- chooseInt (1, maxLen)
    replicateM len genLetter

genEncodedStrings :: Gen [Seq Letter]
genEncodedStrings = go maxBase4Digits
  where
    go remaining
      | remaining <= 1 = pure []
      | otherwise = do
          continue <- arbitrary
          if not continue
            then pure []
            else do
              letters <- genNonEmptySeqLetter (remaining - 1)
              let used = Seq.length letters + 1
              rest <- go (remaining - used)
              pure (letters : rest)

shrinkNonEmptySeqLetter :: Seq Letter -> [Seq Letter]
shrinkNonEmptySeqLetter =
  filter (not . Seq.null) . map Seq.fromList . shrinkList (const []) . Foldable.toList

shrinkEncodedStrings :: [Seq Letter] -> [[Seq Letter]]
shrinkEncodedStrings =
  shrinkList shrinkNonEmptySeqLetter

genChainForLetters :: Seq Letter -> Gen Chain
genChainForLetters letters =
  Seq.fromList <$> traverse genSite (Foldable.toList letters)
  where
    genSite :: Letter -> Gen Site
    genSite = \case
      Ψ -> SpinorSite . MkSpinor <$> chooseInt (1, 16)
      _ -> VectorSite . MkVector <$> elements [-4 .. 4]

genEncodedStringsAndChains :: Gen ([Seq Letter], [Chain])
genEncodedStringsAndChains = do
  strings <- genEncodedStrings
  chains <- traverse genChainForLetters strings
  pure (strings, chains)

genMultiTrBitsChunks :: Gen [MultiTrBits]
genMultiTrBitsChunks = do
  (strings, chains) <- genEncodedStringsAndChains
  pure $ zipWith (\str ch -> MkMultiTrBits (encodeStrings [str]) (encodeChains [ch])) strings chains

genBase4ChunkNoZero :: Int -> Gen Word32
genBase4ChunkNoZero maxDigits = do
  len <- chooseInt (1, maxDigits)
  digits <- replicateM len (elements [1 .. 3 :: Word32])
  pure $ List.foldl' (\acc d -> 4 * acc + d) 0 digits

genBase4ChunksSeparatedByZero :: Gen [Word32]
genBase4ChunksSeparatedByZero = go maxBase4Digits
  where
    go remaining
      | remaining <= 0 = pure []
      | otherwise = do
          continue <- arbitrary
          if not continue
            then pure []
            else do
              chunk <- genBase4ChunkNoZero remaining
              let used = numBase4DigitsNoZero chunk
              rest <- go (remaining - used - 1)
              pure (chunk : rest)

prop_splitAtZeroDigitsRoundTrip :: Property
prop_splitAtZeroDigitsRoundTrip =
  forAll genBase4ChunksSeparatedByZero $ \chunks ->
    splitAtZeroDigits4 (join chunks) === chunks
  where
    join = List.foldl' step 0
    step acc chunk
      | acc == 0 = chunk
      | otherwise = acc * (4 ^ (numBase4DigitsNoZero chunk + 1)) + chunk

prop_numBase4DigitsNoZeroCorrect :: Property
prop_numBase4DigitsNoZeroCorrect =
  forAll (genBase4ChunkNoZero 12) $ \chunk ->
    let digits = takeWhile (> 0) $ iterate (`div` 4) chunk
    in numBase4DigitsNoZero chunk === length digits

prop_joinSplitMultiTrBitsOnChunks :: Property
prop_joinSplitMultiTrBitsOnChunks =
  forAll genMultiTrBitsChunks $ \chunks ->
    splitMultiTrBits (joinMultiTrBits chunks) === chunks

genSingletOp :: Int -> Gen Op
genSingletOp maxLetters = do
  letters <- genNonEmptySeqLetter maxLetters
  case singletOpsFromLetters letters of
    []  -> genSingletOp maxLetters
    ops -> elements ops

genMultiSingletOp :: Int -> Gen (MultiSet Op)
genMultiSingletOp maxSize = go maxSize []
  where
    go remaining ops
      | remaining <= 1 = pure (MultiSet.fromList ops)
      | otherwise = do
        continue <- arbitrary
        if not continue
          then pure (MultiSet.fromList ops)
          else do
            op@(MkOp letters _) <- genSingletOp remaining
            let opLen = Seq.length letters
            go (remaining - opLen - 1) (op:ops)

prop_encodeStringsRoundTrip :: Property
prop_encodeStringsRoundTrip =
  forAllShrink genEncodedStrings shrinkEncodedStrings $ \strings ->
    decodeStrings (encodeStrings strings) === strings

prop_encodeChainsRoundTrip :: Property
prop_encodeChainsRoundTrip =
  forAll genEncodedStringsAndChains $ \(strings, chains) ->
    decodeChains (map (fmap letterSiteType) strings) (encodeChains chains) === chains

prop_singleTrDetection :: Property
prop_singleTrDetection =
  forAll (genSingletOp maxSingletOpSize) $ \op ->
    isSingleTr (multiTrFromOp op) === True
  where
    maxSingletOpSize = 10

prop_mkTrRoundTrip :: Property
prop_mkTrRoundTrip =
  forAll (genSingletOp maxSingletOpSize) $ \op ->
    unTr (mkTr op) === op
  where
    maxSingletOpSize = 10

prop_showReadTrRoundTrip :: Property
prop_showReadTrRoundTrip =
  forAll (genSingletOp maxSingletOpSize) $ \op ->
    let tr = mkTr op
    in readMaybe (show tr) === Just tr
  where
    maxSingletOpSize = 10

prop_multiTrFromOpsRoundTrip :: Property
prop_multiTrFromOpsRoundTrip =
  forAll (genMultiSingletOp maxMultiOpSize) $ \ops ->
    multiTrToOps (multiTrFromOps ops) === ops
  where
    maxMultiOpSize = 10

prop_multiTrToTermsCorrectness :: Property
prop_multiTrToTermsCorrectness =
  forAll (genMultiSingletOp maxMultiOpSize) $ \ops ->
    multiTrToTerms (multiTrFromOps ops) === MultiSet.map mkTr ops
  where
    maxMultiOpSize = 10

prop_splitJoinMultiTrBitsOnEncodedMultiTr :: Property
prop_splitJoinMultiTrBitsOnEncodedMultiTr =
  forAll (genMultiSingletOp maxMultiOpSize) $ \ops ->
    let encoded = encodeMultiTrOps ops
    in joinMultiTrBits (splitMultiTrBits encoded) === encoded
  where
    maxMultiOpSize = 10

tests :: TestTree
tests =
  testGroup
    "MultiTr"
    [ testCase "an operator that needs more than 16 places is an error" $ do
        let power n = MkOp (Seq.replicate n X) (Seq.replicate n (VectorSite (MkVector 0)))
            fits ops = do
              result <- try (evaluate (multiTrFromOps (MultiSet.fromList ops)))
              pure (either (\e -> const False (e :: ErrorCall)) ((== MultiSet.fromList ops) . multiTrToOps) result)
            joins a b = do
              result <- try (evaluate (multiTrFromOp a <> multiTrFromOp b))
              pure (either (\e -> const False (e :: ErrorCall)) ((== MultiSet.fromList [a, b]) . multiTrToOps) result)
        assertEqual "one trace of 16 and of 17 letters" [True, False] =<< mapM (fits . pure . power) [16, 17]
        assertEqual "7 + 8 and 8 + 8 letters" [True, False] =<< mapM (\n -> fits [power n, power 8]) [7, 8]
        assertEqual "the products of two traces" [True, False] =<< mapM (\n -> joins (power n) (power 8)) [7, 8]
    , testProperty
        "encodeStrings round-trips"
        prop_encodeStringsRoundTrip
    , testProperty
        "encodeChains round-trips"
        prop_encodeChainsRoundTrip
    , testProperty
        "splitAtZeroDigits splits base-4 chunks on 0 digits"
        prop_splitAtZeroDigitsRoundTrip
    , testProperty
        "numBase4DigitsNoZero counts nonzero base-4 digits"
        prop_numBase4DigitsNoZeroCorrect
    , testProperty
        "splitMultiTrBits . joinMultiTrBits = id on valid chunks"
        prop_joinSplitMultiTrBitsOnChunks
    , testProperty
        "isSingleTr correctly detects single traces"
        prop_singleTrDetection
    , testProperty
        "mkTr round-trips"
        prop_mkTrRoundTrip
    , testProperty
        "read . show round-trips for Tr"
        prop_showReadTrRoundTrip
    , testProperty
        "multiTrFromOps round-trips"
        prop_multiTrFromOpsRoundTrip
    , testProperty
        "multiTrToTerms agrees with map mkTr"
        prop_multiTrToTermsCorrectness
    , testProperty
        "joinMultiTrBits . splitMultiTrBits = id on encoded multi-traces"
        prop_splitJoinMultiTrBitsOnEncodedMultiTr
    , testCase "different scan operators have different names in the paths" $ do
        let sets = [[], [trXX], [trPP], [trXX, trPP], [trXX, trXXXX], [trXX, trPP, trXXXX]]
        assertEqual "the number of names" (length sets) (Set.size (Set.fromList (map scanOpsSlug sets)))
    ]
