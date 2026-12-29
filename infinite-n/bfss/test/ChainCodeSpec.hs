{-# LANGUAGE DataKinds #-}

-- | The integer-form site moves of "BFSS.ChainCode" against the same moves
-- done step by step with 'swapSites' and 'contractSites', on every singlet
-- chain of a few short site-type strings.
module ChainCodeSpec (tests) where

import BFSS.Chain              (Chain, SiteType (..), Struct,
                                admissibleClosedChains, chainWeight,
                                contractSites, swapSites)
import BFSS.ChainCode          (decodeChain, encodeChain, moveThenContractStruct,
                                rotateStruct, swapSiteFromTo, swapSiteToEnd,
                                encodeWeight, decodeWeight)
import BFSS.Util               (mapTerms)
import Bootstrap.Math.FreeVect (vec)
import Control.Monad           (forM_)
import Data.Foldable           qualified as Foldable
import Data.Sequence           (Seq)
import Data.Sequence           qualified as Seq
import Test.Tasty              (TestTree, testGroup)
import Test.Tasty.HUnit        (assertEqual, testCase)

-- | Site-type strings with some tens of singlet chains each (the moves by
-- adjacent swaps that the tests compare against are slow, so no
-- spinor-heavy long strings).
strings :: [Seq SiteType]
strings = map Seq.fromList
  [ [VectorTy, VectorTy, VectorTy, VectorTy]
  , [VectorTy, VectorTy, SpinorTy, SpinorTy]
  , [SpinorTy, VectorTy, VectorTy, SpinorTy]
  , [VectorTy, VectorTy, VectorTy, VectorTy, VectorTy, VectorTy]
  , [SpinorTy, VectorTy, VectorTy, VectorTy, VectorTy, SpinorTy]
  ]

-- | The site at position a carried to position b by adjacent swaps.
moveByAdjacentSwaps :: Int -> Int -> Chain -> Struct
moveByAdjacentSwaps a b chain
  | a <= b    = Foldable.foldl' (\struct i -> mapTerms (swapSites i) struct) (vec chain) [a .. b - 1]
  | otherwise = Foldable.foldl' (\struct i -> mapTerms (swapSites i) struct) (vec chain) [a - 1, a - 2 .. b]

tests :: TestTree
tests = testGroup "ChainCode"
  [ testCase "decodeWeight inverts encodeWeight on the weight through every position" $
      forM_ strings $ \tys -> forM_ (admissibleClosedChains tys) $ \chain ->
        forM_ [0 .. Seq.length chain] $ \k ->
          let w = chainWeight (Seq.take k chain)
          in assertEqual (show (chain, k)) w (decodeWeight (encodeWeight w))
  , testCase "decodeChain inverts encodeChain" $
      forM_ strings $ \tys -> forM_ (admissibleClosedChains tys) $ \chain ->
        assertEqual (show chain) chain (decodeChain (Seq.length chain) (encodeChain chain))
  , testCase "swapSiteFromTo equals the adjacent swaps, every chain, every a and b" $
      forM_ strings $ \tys -> forM_ (admissibleClosedChains tys) $ \chain ->
        let n = Seq.length chain
        in forM_ [ (a, b) | a <- [0 .. n - 1], b <- [0 .. n - 1] ] $ \(a, b) ->
          assertEqual (show (chain, a, b)) (moveByAdjacentSwaps a b chain) (swapSiteFromTo a b chain)
  , testCase "swapSiteToEnd equals the adjacent swaps" $
      forM_ strings $ \tys -> forM_ (admissibleClosedChains tys) $ \chain ->
        let n = Seq.length chain
        in forM_ [0 .. n - 1] $ \i ->
          assertEqual (show (chain, i)) (moveByAdjacentSwaps i (n - 1) chain) (swapSiteToEnd i chain)
  , testCase "rotateStruct equals moving the first site to the end r times" $
      forM_ strings $ \tys -> forM_ (admissibleClosedChains tys) $ \chain ->
        let n = Seq.length chain
        in forM_ [0 .. n] $ \r ->
          assertEqual (show (chain, r))
            (iterate (mapTerms (moveByAdjacentSwaps 0 (n - 1))) (vec chain) !! r)
            (rotateStruct r (vec chain))
  , testCase "moveThenContractStruct equals the move followed by contractSites" $
      forM_ strings $ \tys -> forM_ (admissibleClosedChains tys) $ \chain ->
        let n = Seq.length chain
            -- Only sites of the same kind contract.
            sameKind j = Seq.index tys 0 == Seq.index tys j
        in forM_ [ j | j <- [1 .. n - 1], sameKind j ] $ \j ->
          assertEqual (show (chain, j))
            (mapTerms (contractSites (j - 1)) (moveByAdjacentSwaps 0 (j - 1) chain))
            (moveThenContractStruct j (vec chain))
  ]
