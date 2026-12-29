{-# LANGUAGE DataKinds           #-}
{-# LANGUAGE ScopedTypeVariables #-}
{-# LANGUAGE TypeApplications    #-}
{-# LANGUAGE TypeOperators       #-}

module RepresentationSpec (tests) where

import Bootstrap.Math.FreeVect (vec, (*^))
import Bootstrap.Math.FreeVect qualified as FreeVect
import Control.Monad           (forM_)
import Data.Map.Strict         qualified as Map
import Data.Matrix             qualified as Matrix
import Data.Proxy              (Proxy (..))
import GHC.TypeNats            (KnownNat, natVal)
import Math.Bn.Fusion          (HasFusion, fuseIntertwinersSymbolic,
                                fusionMatrix, swapTensor, unFusionMatrix,
                                unfuseIntertwinersSymbolic)
import Math.Bn.Representation  (Generator, HasBasis (basis), HasHighestWeight,
                                Representation, Vector, action,
                                cartanGenerators, casimirAction, casimirAction',
                                casimirEigenvalue, conjugateGenerator,
                                dotGenerator, lieCommutator, type (⊗),
                                weightSpaceMap)
import Math.Bn.Spinor          (Spinor, dimSpinor, gammaMatrix, gammaVtoSS)
import Math.Bn.Weight          (HasWeight (..), toNaturalBasis)
import Math.FreeVectUtil       (dotFreeVect, kroneckerDelta, toSparseMatrix)
import Test.Tasty              (TestTree, testGroup)
import Test.Tasty.HUnit        (Assertion, assertEqual, testCase)

assertCartanWeights
  :: forall v n .
     (HasBasis (v n), Representation v n, HasWeight v n, Show (v n))
  => Proxy (v n)
  -> Assertion
assertCartanWeights _ =
  forM_ (basis @(v n)) $ \v ->
    assertEqual
      ("cartan action mismatch on basis vector " <> show v)
      (fmap (\c -> c *^ vec v) (toNaturalBasis (weight v)))
      (fmap (\h -> action h (vec v)) cartanGenerators)

assertLieRepresentation
  :: forall v n .
     (HasBasis (v n), Representation v n, Show (v n))
  => Proxy (v n)
  -> Assertion
assertLieRepresentation _ =
  forM_ basisTriples $ \(g1, g2, v) ->
    assertEqual
      ("lie representation mismatch for g1=" <> show g1 <> ", g2=" <> show g2 <> ", v=" <> show v)
      (action (lieCommutator g1 g2) (vec v))
      (act2 g1 g2 v - act2 g2 g1 v)
  where
    basisTriples = [(g1, g2, v) | g1 <- basis, g2 <- basis, v <- basis @(v n)]

    act2 g1 g2 v =
      FreeVect.evalFreeVect (action (vec g1) . vec) $
      action (vec g2) (vec v)

assertCartanNorms :: forall n . KnownNat n => Proxy n -> Assertion
assertCartanNorms _ =
  assertEqual "Cartan generator norms should all be 1" (pure 1) cartanNorms
  where
    cartanNorms =
      fmap
      (\h -> dotFreeVect dotGenerator (FreeVect.mapBasis conjugateGenerator h) h)
      (cartanGenerators @n)

assertCasimirEquation
  :: forall v n .
     (HasBasis (v n), Representation v n, HasHighestWeight n v, Show (v n))
  => Proxy (v n)
  -> Assertion
assertCasimirEquation p =
  forM_ (basis @(v n)) $ \v -> do
    let expected = casimirEigenvalue p *^ vec v
    assertEqual ("casimirAction mismatch on basis vector " <> show v) expected (casimirAction v)
    assertEqual ("casimirAction' mismatch on basis vector " <> show v) expected (casimirAction' v)

assertCliffordRelations :: Int -> Assertion
assertCliffordRelations d =
  forM_ [(i, j) | i <- [1 .. d], j <- [1 .. d]] $ \(i, j) ->
    assertEqual
      ("clifford relation mismatch for i=" <> show i <> ", j=" <> show j)
      (Matrix.scaleMatrix (2 * kroneckerDelta i j) (Matrix.identity (dimSpinor d)))
      (gammaMatrix d i * gammaMatrix d j + gammaMatrix d j * gammaMatrix d i)

assertFusionUnFusionInverses
  :: forall r1 r2 n .
     HasFusion r1 r2 n
  => Proxy ((r1 ⊗ r2) n)
  -> Assertion
assertFusionUnFusionInverses _ =
  forM_ nonTrivialWeights $ \mu -> do
    let f = fusionMatrix p mu
    let u = unFusionMatrix p mu
    let ident = Matrix.identity (Matrix.nrows f)
    assertEqual ("fusion*unfusion should be identity at weight " <> show mu) ident (f * u)
    assertEqual ("unfusion*fusion should be identity at weight " <> show mu) ident (u * f)
  where
    p = Proxy @(r1 ⊗ r2)
    nonTrivialWeights =
      [ mu
      | (mu, ws) <- Map.toList (weightSpaceMap @(r1 ⊗ r2) @n)
      , length ws > 1
      ]

assertSymbolicIntertwinerInverses
  :: forall r1 r2 n .
     HasFusion r1 r2 n
  => Proxy ((r1 ⊗ r2) n)
  -> Assertion
assertSymbolicIntertwinerInverses _ =
  do
    -- unfuse . fuse should be identity on tuples
    forM_ tupleBasis $ \uv -> do
      let fusedThenUnfused =
            FreeVect.evalFreeVect unfuseIntertwinersSymbolic (fuseIntertwinersSymbolic uv)
      assertEqual
        ("unfuse(fuse(uv)) mismatch for uv=" <> showUV uv)
        (vec uv)
        fusedThenUnfused

    -- fuse . unfuse should be identity on tensors
    forM_ (basis @((r1 ⊗ r2) n)) $ \t -> do
      let unfusedThenFused =
            FreeVect.evalFreeVect fuseIntertwinersSymbolic (unfuseIntertwinersSymbolic t)
      assertEqual
        ("fuse(unfuse(t)) mismatch for t=" <> show t)
        (vec t)
        unfusedThenFused
  where
    tupleBasis = [(u, v) | u <- basis @(r1 n), v <- basis @(r2 n)]
    showUV (u, v) = "(" <> show u <> ", " <> show v <> ")"

testToSparseMatrixRectangular :: TestTree
testToSparseMatrixRectangular = testCase "rectangular" $ do
  let mat =
        Matrix.fromLists
          [ [0, 2, 0]
          , [3, 0, 4]
          ] :: Matrix.Matrix Int
      expected =
        FreeVect.fromList
          [ ((1, 2), 2)
          , ((2, 1), 3)
          , ((2, 3), 4)
          ] :: FreeVect.FreeVect (Int, Int) Int
  assertEqual "sparse entries should match nonzero matrix entries" expected (toSparseMatrix mat)

testToSparseMatrixAllZero :: TestTree
testToSparseMatrixAllZero = testCase "all-zero" $ do
  let mat = Matrix.zero 3 2 :: Matrix.Matrix Int
  assertEqual "all-zero matrix should map to zero free vector" (0 :: FreeVect.FreeVect (Int, Int) Int) (toSparseMatrix mat)

testToSparseMatrixIdentity :: TestTree
testToSparseMatrixIdentity = testCase "identity" $ do
  let mat = Matrix.identity 3 :: Matrix.Matrix Int
      expected =
        FreeVect.fromList
          [ ((1, 1), 1)
          , ((2, 2), 1)
          , ((3, 3), 1)
          ] :: FreeVect.FreeVect (Int, Int) Int
  assertEqual "identity matrix should keep only diagonal ones" expected (toSparseMatrix mat)

assertGammaVtoSSSymmetric :: forall n . KnownNat n => Proxy n -> Assertion
assertGammaVtoSSSymmetric _ =
  forM_ (basis @(Vector n)) $ \v ->
    let gammaTensor = gammaVtoSS @n v
        rhs = paritySign *^ FreeVect.mapBasis swapTensor gammaTensor
        relationName = if paritySign == 1 then "symmetric" else "antisymmetric"
     in
    assertEqual
      ("gammaVtoSS should be " <> relationName <> " under spinor factor swap for v=" <> show v)
      gammaTensor
      rhs
  where
    paritySign :: Rational
    paritySign =
      if nVal `mod` 4 == 0 || nVal `mod` 4 == 1 then 1 else -1
    nVal = fromIntegral (natVal @n Proxy) :: Int

tests :: TestTree
tests =
  testGroup
    "Representation theory"
    [ testGroup
        "cartan-weights"
        [ testCase "vec-n1" (assertCartanWeights (Proxy @(Vector 1)))
        , testCase "vec-n2" (assertCartanWeights (Proxy @(Vector 2)))
        , testCase "vec-n3" (assertCartanWeights (Proxy @(Vector 3)))
        , testCase "vec-n4" (assertCartanWeights (Proxy @(Vector 4)))
        , testCase "generator-n1" (assertCartanWeights (Proxy @(Generator 1)))
        , testCase "generator-n2" (assertCartanWeights (Proxy @(Generator 2)))
        , testCase "generator-n3" (assertCartanWeights (Proxy @(Generator 3)))
        , testCase "generator-n4" (assertCartanWeights (Proxy @(Generator 4)))
        , testCase "spinor-n1" (assertCartanWeights (Proxy @(Spinor 1)))
        , testCase "spinor-n2" (assertCartanWeights (Proxy @(Spinor 2)))
        , testCase "spinor-n3" (assertCartanWeights (Proxy @(Spinor 3)))
        , testCase "spinor-n4" (assertCartanWeights (Proxy @(Spinor 4)))
        ]
    , testGroup
        "lie-representation"
        [ testCase "vec-n1" (assertLieRepresentation (Proxy @(Vector 1)))
        , testCase "vec-n2" (assertLieRepresentation (Proxy @(Vector 2)))
        , testCase "vec-n3" (assertLieRepresentation (Proxy @(Vector 3)))
        , testCase "vec-n4" (assertLieRepresentation (Proxy @(Vector 4)))
        , testCase "generator-n1" (assertLieRepresentation (Proxy @(Generator 1)))
        , testCase "generator-n2" (assertLieRepresentation (Proxy @(Generator 2)))
        , testCase "generator-n3" (assertLieRepresentation (Proxy @(Generator 3)))
        , testCase "generator-n4" (assertLieRepresentation (Proxy @(Generator 4)))
        , testCase "spinor-n1" (assertLieRepresentation (Proxy @(Spinor 1)))
        , testCase "spinor-n2" (assertLieRepresentation (Proxy @(Spinor 2)))
        , testCase "spinor-n3" (assertLieRepresentation (Proxy @(Spinor 3)))
        , testCase "spinor-n4" (assertLieRepresentation (Proxy @(Spinor 4)))
        ]
    , testGroup
        "cartan-norms"
        [ testCase "n1" (assertCartanNorms (Proxy @1))
        , testCase "n2" (assertCartanNorms (Proxy @2))
        , testCase "n3" (assertCartanNorms (Proxy @3))
        , testCase "n4" (assertCartanNorms (Proxy @4))
        ]
    , testGroup
        "casimir-equation"
        [ testCase "vec-n1" (assertCasimirEquation (Proxy @(Vector 1)))
        , testCase "vec-n2" (assertCasimirEquation (Proxy @(Vector 2)))
        , testCase "vec-n3" (assertCasimirEquation (Proxy @(Vector 3)))
        , testCase "vec-n4" (assertCasimirEquation (Proxy @(Vector 4)))
        , testCase "generator-n1" (assertCasimirEquation (Proxy @(Generator 1)))
        , testCase "generator-n2" (assertCasimirEquation (Proxy @(Generator 2)))
        , testCase "generator-n3" (assertCasimirEquation (Proxy @(Generator 3)))
        , testCase "generator-n4" (assertCasimirEquation (Proxy @(Generator 4)))
        ]
    , testGroup
        "clifford-relations"
        [ testCase "d3 (n1)" (assertCliffordRelations 3)
        , testCase "d5 (n2)" (assertCliffordRelations 5)
        , testCase "d7 (n3)" (assertCliffordRelations 7)
        , testCase "d9 (n4)" (assertCliffordRelations 9)
        ]
    , testGroup
        "fusion-unfusion-inverse"
        [ testCase "vec⊗vec-n1" (assertFusionUnFusionInverses (Proxy @((Vector ⊗ Vector) 1)))
        , testCase "vec⊗vec-n2" (assertFusionUnFusionInverses (Proxy @((Vector ⊗ Vector) 2)))
        , testCase "vec⊗spinor-n2" (assertFusionUnFusionInverses (Proxy @((Vector ⊗ Spinor) 2)))
        , testCase "spinor⊗vec-n1" (assertFusionUnFusionInverses (Proxy @((Spinor ⊗ Vector) 1)))
        , testCase "spinor⊗vec-n2" (assertFusionUnFusionInverses (Proxy @((Spinor ⊗ Vector) 2)))
        , testCase "spinor⊗spinor-n1" (assertFusionUnFusionInverses (Proxy @((Spinor ⊗ Spinor) 1)))
        , testCase "spinor⊗spinor-n2" (assertFusionUnFusionInverses (Proxy @((Spinor ⊗ Spinor) 2)))
        ]
    , testGroup
        "symbolic-intertwiner-inverse"
        [ testCase "vec⊗vec-n1" (assertSymbolicIntertwinerInverses (Proxy @((Vector ⊗ Vector) 1)))
        , testCase "vec⊗vec-n2" (assertSymbolicIntertwinerInverses (Proxy @((Vector ⊗ Vector) 2)))
        , testCase "vec⊗spinor-n1" (assertSymbolicIntertwinerInverses (Proxy @((Vector ⊗ Spinor) 1)))
        , testCase "vec⊗spinor-n2" (assertSymbolicIntertwinerInverses (Proxy @((Vector ⊗ Spinor) 2)))
        , testCase "spinor⊗vec-n1" (assertSymbolicIntertwinerInverses (Proxy @((Spinor ⊗ Vector) 1)))
        , testCase "spinor⊗vec-n2" (assertSymbolicIntertwinerInverses (Proxy @((Spinor ⊗ Vector) 2)))
        , testCase "spinor⊗spinor-n1" (assertSymbolicIntertwinerInverses (Proxy @((Spinor ⊗ Spinor) 1)))
        , testCase "spinor⊗spinor-n2" (assertSymbolicIntertwinerInverses (Proxy @((Spinor ⊗ Spinor) 2)))
        ]
    , testGroup
        "to-sparse-matrix"
        [ testToSparseMatrixRectangular
        , testToSparseMatrixAllZero
        , testToSparseMatrixIdentity
        ]
    , testGroup
        "gammaVtoSS-symmetric"
        [ testCase "n1" (assertGammaVtoSSSymmetric (Proxy @1))
        , testCase "n2" (assertGammaVtoSSSymmetric (Proxy @2))
        , testCase "n3" (assertGammaVtoSSSymmetric (Proxy @3))
        , testCase "n4" (assertGammaVtoSSSymmetric (Proxy @4))
        ]
    ]
