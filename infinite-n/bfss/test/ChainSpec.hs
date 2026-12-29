{-# LANGUAGE DataKinds        #-}
{-# LANGUAGE OverloadedLists  #-}
{-# LANGUAGE TypeApplications #-}

module ChainSpec (tests) where

import BFSS.Chain              (Chain, SiteType (..), admissibleClosedChains,
                                admissibleOpenChainsList,
                                admissibleOpenChainsMap, chainWeight,
                                conjugateChain, contractSites,
                                isAdmissibleChainPart,
                                repDimensionFromChainProjector, spinorMetric,
                                swapSites, twiceVectorMetric)
import BFSS.Util               (mapTerms)
import Bootstrap.Math.FreeVect (vec, (*^))
import Data.Foldable           qualified as Foldable
import Data.List               (tails)
import Data.Map.Strict         qualified as Map
import Data.Sequence           (Seq)
import Data.Sequence           qualified as Seq
import Math.Bn.Representation  (HasBasis (basis), Vector)
import Math.Bn.Spinor          (Spinor)
import Math.Bn.Weight          (Weight, dimHighestWeightIrrep)
import Test.Tasty              (TestTree, testGroup)
import Test.Tasty.HUnit        (Assertion, assertEqual, testCase)

testAdmissibleOpenChainsFromList :: [(Weight 4, Chain)] -> Assertion
testAdmissibleOpenChainsFromList chainsWithWeights =
  mapM_ checkOne chainsWithWeights
  where
    checkOne (w, chain) = do
      assertEqual "chain should be admissible at its final weight" True (isAdmissibleChainPart w chain)
      assertEqual "chainWeight should match listed weight" w (chainWeight chain)

testAdmissibleClosedChainsFromList :: [Chain] -> Assertion
testAdmissibleClosedChainsFromList chains =
  mapM_ checkOne chains
  where
    checkOne chain = do
      assertEqual "closed chain should be admissible at weight 0" True (isAdmissibleChainPart 0 chain)
      assertEqual "closed chain should have total weight 0" 0 (chainWeight chain)

testConjugateChainInvolution :: [Chain] -> Assertion
testConjugateChainInvolution chains =
  mapM_ checkOne chains
  where
    checkOne chain =
      assertEqual
        "conjugateChain should be its own inverse"
        (vec chain)
        (mapTerms conjugateChain (mapTerms conjugateChain (vec chain)))

swapIndices :: Chain -> [Int]
swapIndices chain =
  [ i
  | (i, _ : _ : _) <- zip [0 ..] (tails (Foldable.toList chain))
  ]

testSwapSitesInvolution :: [Chain] -> Assertion
testSwapSitesInvolution chains =
  mapM_ checkChain chains
  where
    checkChain chain =
      mapM_ (checkIndex chain) (swapIndices chain)
    checkIndex chain i =
      assertEqual
        ("swapSites should be its own inverse at index " ++ show i)
        (vec chain)
        (mapTerms (swapSites i) (mapTerms (swapSites i) (vec chain)))

testOpenChainDimensions :: Seq SiteType -> Assertion
testOpenChainDimensions tys =
  mapM_ checkWeight (Map.toList (admissibleOpenChainsMap tys))
  where
    checkWeight (lambda, chains) =
      mapM_ (checkChain lambda) chains

    checkChain lambda chain =
      assertEqual
        "weight-based irrep dimension should agree with projector dimension"
        (Just (dimHighestWeightIrrep lambda))
        (repDimensionFromChainProjector chain)

testOpenChainMapTotalDimension :: Seq SiteType -> Assertion
testOpenChainMapTotalDimension tys =
  assertEqual
    "sum of irrep dimensions with multiplicity should match tensor-product dimension"
    expectedDim
    actualDim
  where
    openChainMap = admissibleOpenChainsMap tys

    actualDim =
      sum
        [ dimHighestWeightIrrep lambda * fromIntegral (length chains)
        | (lambda, chains) <- Map.toList openChainMap
        ]

    expectedDim =
      9 ^ vectorCount * 16 ^ spinorCount

    vectorCount = length (filter (== VectorTy) (Foldable.toList tys))
    spinorCount = length (filter (== SpinorTy) (Foldable.toList tys))

cases :: [(String, Seq SiteType)]
cases =
  [ ("empty", [])
  , ("single-vector", [VectorTy])
  , ("single-spinor", [SpinorTy])
  , ("vec-vec", [VectorTy, VectorTy])
  , ("vec-spinor-vec", [VectorTy, SpinorTy, VectorTy])
  , ("spinor-vec-spinor-vec", [SpinorTy, VectorTy, SpinorTy, VectorTy])
  , ("alternating-5", [VectorTy, SpinorTy, VectorTy, SpinorTy, VectorTy])
  , ("alternating-6", [VectorTy, SpinorTy, VectorTy, SpinorTy, VectorTy, SpinorTy])
  , ("spinor-leading-6", [SpinorTy, VectorTy, SpinorTy, VectorTy, SpinorTy, VectorTy])
  , ("vector-heavy-6", [VectorTy, VectorTy, SpinorTy, VectorTy, VectorTy, SpinorTy])
  , ("spinor-heavy-6", [SpinorTy, SpinorTy, VectorTy, SpinorTy, SpinorTy, VectorTy])
  , ("mixed-7", [VectorTy, SpinorTy, SpinorTy, VectorTy, SpinorTy, VectorTy, VectorTy])
  ]

dimensionCases :: [(String, Seq SiteType)]
dimensionCases =
  [ ("empty", [])
  , ("single-vector", [VectorTy])
  , ("single-spinor", [SpinorTy])
  , ("vec-vec", [VectorTy, VectorTy])
  , ("vec-spinor-vec", [VectorTy, SpinorTy, VectorTy])
  , ("spinor-vec-spinor-vec", [SpinorTy, VectorTy, SpinorTy, VectorTy])
  , ("alternating-5", [VectorTy, SpinorTy, VectorTy, SpinorTy, VectorTy])
  ]

caseData :: [(String, [(Weight 4, Chain)], [Chain])]
caseData =
  [ (name, openChains, closedChains)
  | (name, tys) <- cases
  , let openChains = admissibleOpenChainsList tys
  , let closedChains = admissibleClosedChains tys
  ]

caseLabel :: String -> [(w, Chain)] -> [Chain] -> String
caseLabel name openChains closedChains =
  name
    ++ " (open="
    ++ show (length openChains)
    ++ ", closed="
    ++ show (length closedChains)
    ++ ")"

tests :: TestTree
tests =
  testGroup
    "Chain"
    [ testGroup
        "admissible-open"
        [ testCase (caseLabel name openChains closedChains) (testAdmissibleOpenChainsFromList openChains)
        | (name, openChains, closedChains) <- caseData
        ]
    , testGroup
        "admissible-closed"
        [ testCase (caseLabel name openChains closedChains) (testAdmissibleClosedChainsFromList closedChains)
        | (name, openChains, closedChains) <- caseData
        ]
    , testGroup
        "conjugate-involution-open"
        [ testCase (caseLabel name openChains closedChains) $
            testConjugateChainInvolution
              [ chain
              | (_, chain) <- openChains
              ]
        | (name, openChains, closedChains) <- caseData
        ]
    , testGroup
        "conjugate-involution-closed"
        [ testCase (caseLabel name openChains closedChains) $
            testConjugateChainInvolution closedChains
        | (name, openChains, closedChains) <- caseData
        ]
    , testGroup
        "swapSites-involution-open"
        [ testCase (caseLabel name openChains closedChains) $
            testSwapSitesInvolution
              [ chain
              | (_, chain) <- openChains
              ]
        | (name, openChains, closedChains) <- caseData
        ]
    , testGroup
        "swapSites-involution-closed"
        [ testCase (caseLabel name openChains closedChains) $
            testSwapSitesInvolution closedChains
        | (name, openChains, closedChains) <- caseData
        ]
    , testGroup
        "open-chain-dimensions"
        [ testCase name (testOpenChainDimensions tys)
        | (name, tys) <- dimensionCases
        ]
    , testGroup
        "open-chain-map-total-dimension"
        [ testCase name (testOpenChainMapTotalDimension tys)
        | (name, tys) <- cases
        ]
    , testCase "contractSites 0 twiceVectorMetric has the expected normalization" $
        assertEqual
          "vector metric contraction should equal twice the vector dimension"
          (fromIntegral (2 * length (basis @(Vector 4))) *^ vec Seq.empty)
          (contractSites 0 twiceVectorMetric)
    , testCase "contractSites 0 spinorMetric has the expected normalization" $
        assertEqual
          "spinor metric contraction should equal the spinor dimension"
          (fromIntegral (length (basis @(Spinor 4))) *^ vec Seq.empty)
          (contractSites 0 spinorMetric)
    ]
