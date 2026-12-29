{-# LANGUAGE DataKinds           #-}
{-# LANGUAGE ScopedTypeVariables #-}
{-# LANGUAGE TypeApplications    #-}

module QuotRemSpec (tests) where

import Data.Bits                 (xor)
import Data.Foldable             qualified as Foldable
import Data.List                 qualified as List
import Data.Maybe                (fromMaybe)
import Data.MultiSet             qualified as MultiSet
import Data.Poly.Multi           (VMultiPoly)
import Data.Poly.Multi           qualified as Multi
import Data.Proxy                (Proxy (..))
import Data.Ratio                ((%))
import Data.Vector               qualified as Vector
import Data.Vector.Unboxed.Sized qualified as UVec
import GHC.TypeNats              (KnownNat, natVal)
import Math.MultiRational        (AffineForm (..), MultiRational,
                                  affineFormToPoly, evalMultiRational,
                                  generateV, mkMultiRationalFromAffineForms,
                                  normalizeAffineForm, quotRemAffineForm,
                                  quotRemNormalizedAffineForm, vars)
import Test.Tasty                (TestTree, testGroup)
import Test.Tasty.HUnit          (assertBool, assertEqual, assertFailure,
                                  testCase)
import Test.Tasty.QuickCheck     qualified as QC

xyVars :: (VMultiPoly 2 Rational, VMultiPoly 2 Rational)
xyVars =
  case Foldable.toList (vars @Rational @2) of
    [x1, x2] -> (x1, x2)
    _        -> error "expected exactly 2 variables"

xyzwVars :: (VMultiPoly 4 Rational, VMultiPoly 4 Rational, VMultiPoly 4 Rational, VMultiPoly 4 Rational)
xyzwVars =
  case Foldable.toList (vars @Rational @4) of
    [x1, x2, x3, x4] -> (x1, x2, x3, x4)
    _                -> error "expected exactly 4 variables"

divisor2 :: AffineForm 2 Rational
divisor2 = MkAffineForm (generateV @2 (\i -> if i == 0 then 2 else -3)) 5

divisor4 :: AffineForm 4 Rational
divisor4 =
  MkAffineForm
    (generateV @4 (\i -> case i of
      0 -> 1
      1 -> -2
      2 -> 3
      _ -> -4
      ))
    7

isZeroInPivotN :: Int -> VMultiPoly n Rational -> Bool
isZeroInPivotN pivotIx r =
  all okTerm (Vector.toList (Multi.unMultiPoly r))
  where
    okTerm (pow, c) = c == 0 || (UVec.toList pow !! pivotIx) == 0

genCoeff :: QC.Gen Rational
genCoeff = do
  n <- QC.chooseInt (-3, 3)
  d <- QC.chooseInt (1, 3)
  pure (toInteger n % toInteger d)

genPowers :: forall n . KnownNat n => QC.Gen (UVec.Vector n Word)
genPowers = do
  let dim = fromIntegral (natVal @n Proxy)
  xs <- QC.vectorOf dim ((fromIntegral :: Int -> Word) <$> QC.chooseInt (0, 3))
  pure $
    fromMaybe (error "genPowers: impossible size mismatch") $
      UVec.fromList xs

genPoly :: forall n . KnownNat n => QC.Gen (VMultiPoly n Rational)
genPoly = do
  termCount <- QC.chooseInt (0, 8)
  terms <- QC.vectorOf termCount $ do
    coeff <- genCoeff
    powers <- genPowers @n
    pure (Multi.monomial powers coeff)
  pure (sum terms)

genAffineNonZero :: forall n . KnownNat n => QC.Gen (AffineForm n Rational)
genAffineNonZero = do
  let dim = fromIntegral (natVal @n Proxy)
  coeffList <- QC.suchThat (QC.vectorOf dim genCoeff) (any (/= 0))
  c0 <- genCoeff
  let coeffs = generateV @n (\i -> coeffList !! i)
  pure (MkAffineForm coeffs c0)

firstNonZeroIndex :: [Rational] -> Int
firstNonZeroIndex xs =
  fromMaybe (error "firstNonZeroIndex: expected non-zero coefficient") $
    List.findIndex (/= 0) xs

checkRandomDivision
  :: forall n .
     KnownNat n
  => VMultiPoly n Rational
  -> AffineForm n Rational
  -> QC.Property
checkRandomDivision p af@(MkAffineForm coeffs _) =
  case quotRemAffineForm @n p af of
    Nothing ->
      QC.counterexample "unexpected Nothing for non-zero affine form" False
    Just (q, r) ->
      let divisor = affineFormToPoly af
          pivotIx = firstNonZeroIndex (Foldable.toList coeffs)
          okReconstruct = p == q * divisor + r
          okPivot = isZeroInPivotN pivotIx r
      in QC.counterexample "reconstruction failed or pivot variable leaked into remainder"
           (okReconstruct && okPivot)

propRandomDivision2 :: TestTree
propRandomDivision2 =
  QC.testProperty "random-division-2vars" $
    QC.forAll (genPoly @2) $ \p ->
      QC.forAll (genAffineNonZero @2) $ \af ->
        checkRandomDivision @2 p af

propRandomDivision4 :: TestTree
propRandomDivision4 =
  QC.testProperty "random-division-4vars" $
    QC.forAll (genPoly @4) $ \p ->
      QC.forAll (genAffineNonZero @4) $ \af ->
        checkRandomDivision @4 p af

testExactDivision :: TestTree
testExactDivision = testCase "exact-division" $ do
  let (x1, _) = xyVars
      d = affineFormToPoly divisor2
      qExpected = x1 + 1
      p = qExpected * d
  case quotRemAffineForm @2 p divisor2 of
    Nothing -> assertFailure "expected Just (q, r)"
    Just (q, r) -> do
      assertEqual "exact quotient" qExpected q
      assertEqual "exact remainder" 0 r
      assertEqual "reconstruction" p (q * d + r)

testNonExactDivision :: TestTree
testNonExactDivision = testCase "nonexact-division" $ do
  let (x1, x2) = xyVars
      d = affineFormToPoly divisor2
      p = x1 * x2 + 1
  case quotRemAffineForm @2 p divisor2 of
    Nothing -> assertFailure "expected Just (q, r)"
    Just (q, r) -> do
      assertEqual "reconstruction" p (q * d + r)
      assertBool "remainder has no pivot variable" (isZeroInPivotN 0 r)

testConstantDivisor :: TestTree
testConstantDivisor = testCase "constant-divisor" $ do
  let (x1, _) = xyVars
      p = x1 * x1 + 3
      d = MkAffineForm (generateV @2 (const 0)) 2
      qExpected = Multi.scale (UVec.replicate 0) (1 / 2) p
  case quotRemAffineForm @2 p d of
    Nothing -> assertFailure "expected Just (q, r)"
    Just (q, r) -> do
      assertEqual "constant quotient" qExpected q
      assertEqual "constant remainder" 0 r

testZeroDivisor :: TestTree
testZeroDivisor = testCase "zero-divisor" $ do
  let (x1, _) = xyVars
      p = x1 + 1
      d = MkAffineForm (generateV @2 (const 0)) 0
  assertEqual "zero divisor" Nothing (quotRemAffineForm @2 p d)

testExactDivision4 :: TestTree
testExactDivision4 = testCase "exact-division-4vars" $ do
  let (x1, x2, _, x4) = xyzwVars
      d = affineFormToPoly divisor4
      qExpected = x1 * x2 + x4 + 2
      p = qExpected * d
  case quotRemAffineForm @4 p divisor4 of
    Nothing -> assertFailure "expected Just (q, r)"
    Just (q, r) -> do
      assertEqual "exact quotient (4 vars)" qExpected q
      assertEqual "exact remainder (4 vars)" 0 r
      assertEqual "reconstruction (4 vars)" p (q * d + r)

testNonExactDivision4 :: TestTree
testNonExactDivision4 = testCase "nonexact-division-4vars" $ do
  let (x1, x2, x3, x4) = xyzwVars
      d = affineFormToPoly divisor4
      p = x1 * x3 + x2 * x4 + 1
  case quotRemAffineForm @4 p divisor4 of
    Nothing -> assertFailure "expected Just (q, r)"
    Just (q, r) -> do
      assertEqual "reconstruction (4 vars)" p (q * d + r)
      assertBool "remainder has no pivot variable (4 vars)" (isZeroInPivotN 0 r)

mkMR2 :: VMultiPoly 2 Rational -> [AffineForm 2 Rational] -> MultiRational 2
mkMR2 p qs = mkMultiRationalFromAffineForms p (MultiSet.fromList qs)

testNumMulCancellation :: TestTree
testNumMulCancellation = testCase "num-mul-cancellation" $ do
  let (x1, _) = xyVars
      pole = MkAffineForm (generateV @2 (\i -> if i == 0 then 1 else 0)) 1   -- x1 + 1
      r1 = mkMR2 (x1 + 1) [pole]   -- normalizes/cancels to 1
      r2 = mkMR2 (x1 + 2) []
      expected = r2
  assertEqual "Num (*) should respect cancellation" expected (r1 * r2)

testNumAddSameDenominator :: TestTree
testNumAddSameDenominator = testCase "num-add-same-denominator" $ do
  let pole = MkAffineForm (generateV @2 (\i -> if i == 0 then 1 else 0)) 1   -- x1 + 1
      r1 = mkMR2 1 [pole]
      r2 = mkMR2 1 [pole]
      expected = mkMR2 2 [pole]
  assertEqual "Num (+) same denominator" expected (r1 + r2)

testNumAddDifferentDenominator :: TestTree
testNumAddDifferentDenominator = testCase "num-add-different-denominator" $ do
  let (x1, _) = xyVars
      p1 = MkAffineForm (generateV @2 (\i -> if i == 0 then 1 else 0)) 1      -- x1 + 1
      p2 = MkAffineForm (generateV @2 (\i -> if i == 0 then 1 else 0)) 2      -- x1 + 2
      r1 = mkMR2 1 [p1]
      r2 = mkMR2 1 [p2]
      expectedNumerator = (x1 + 2) + (x1 + 1)                                -- 2*x1 + 3
      expected = mkMR2 expectedNumerator [p1, p2]
  assertEqual "Num (+) different denominators" expected (r1 + r2)

testEvalMultiRationalRegular :: TestTree
testEvalMultiRationalRegular = testCase "eval-multirational-regular-point" $ do
  let (x1, _) = xyVars
      pole = MkAffineForm (generateV @2 (\i -> if i == 0 then 1 else 0)) 1 -- x1 + 1
      r = mkMR2 (x1 + 2) [pole]                                            -- (x1 + 2)/(x1 + 1)
      point = generateV @2 (\i -> if i == 0 then 2 else 3)                  -- x1=2, x2=3
  assertEqual "evaluation at regular point" (Just (4 % 3)) (evalMultiRational r point)

testEvalMultiRationalPole :: TestTree
testEvalMultiRationalPole = testCase "eval-multirational-pole" $ do
  let (x1, _) = xyVars
      pole = MkAffineForm (generateV @2 (\i -> if i == 0 then 1 else 0)) 1 -- x1 + 1
      r = mkMR2 (x1 + 2) [pole]                                            -- (x1 + 2)/(x1 + 1)
      point = generateV @2 (\i -> if i == 0 then -1 else 0)                 -- x1=-1 => pole is 0
  assertEqual "evaluation should fail at a pole" Nothing (evalMultiRational r point)

powKey2 :: UVec.Vector 2 Word -> Int
powKey2 pow = List.foldl' step 146959810 (UVec.toList pow)
  where
    step h w = (h * 16777619) `xor` fromIntegral w

testQuotRemCollisionBucket2 :: TestTree
testQuotRemCollisionBucket2 = testCase "quotrem-intmap-collision-bucket-2vars" $ do
  let seed = 146959810 :: Word
      prime = 16777619 :: Word
      a1 = 0 :: Word
      a2 = 7 :: Word
      b1 = 1 :: Word
      targetHash = ((seed * prime `xor` a1) * prime) `xor` a2
      b2 = targetHash `xor` ((seed * prime `xor` b1) * prime)

      mkPow x y =
        fromMaybe (error "testQuotRemCollisionBucket2: impossible size mismatch") $
          UVec.fromList [x, y]

      powA = mkPow a1 a2
      powB = mkPow b1 b2
      p = Multi.monomial powA 2 + Multi.monomial powB 3
      aff = MkAffineForm (generateV @2 (\i -> if i == 0 then 1 else 0)) 1

  assertBool "collision test requires distinct powers" (powA /= powB)
  assertEqual "constructed powers should share powKey bucket" (powKey2 powA) (powKey2 powB)

  case normalizeAffineForm @2 aff of
    Left _ -> assertFailure "expected non-constant affine form to normalize"
    Right (nAff, _) -> do
      let (q, r) = quotRemNormalizedAffineForm @2 p nAff
      assertEqual "reconstruction under key collision" p (q * affineFormToPoly aff + r)
      assertBool "remainder has no pivot variable under key collision" (isZeroInPivotN 0 r)

tests :: TestTree
tests =
  testGroup
    "QuotRem / MultiRational"
    [ testExactDivision
    , testNonExactDivision
    , testConstantDivisor
    , testZeroDivisor
    , testExactDivision4
    , testNonExactDivision4
    , testNumMulCancellation
    , testNumAddSameDenominator
    , testNumAddDifferentDenominator
    , testEvalMultiRationalRegular
    , testEvalMultiRationalPole
    , testQuotRemCollisionBucket2
    , propRandomDivision2
    , propRandomDivision4
    ]
