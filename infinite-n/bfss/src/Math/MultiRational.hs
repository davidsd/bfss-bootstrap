{-# OPTIONS_GHC -Wno-orphans #-}
{-# LANGUAGE BangPatterns        #-}
{-# LANGUAGE DataKinds           #-}
{-# LANGUAGE DeriveAnyClass      #-}
{-# LANGUAGE DerivingStrategies  #-}
{-# LANGUAGE FlexibleInstances   #-}
{-# LANGUAGE NoFieldSelectors    #-}
{-# LANGUAGE OverloadedRecordDot #-}
{-# LANGUAGE StandaloneDeriving  #-}
{-# LANGUAGE TypeApplications    #-}

-- | A MultiRational is a multivariate rational function where the numerator is
-- a general polynomial of n-variables, and the denominator is a product of
-- affine forms (i.e. linear form plus constant) in the n-variables. We enforce
-- the invariant that the affine forms are always normalized, so that the
-- leading nonzero linear coefficient is 1, and that the numerator does not
-- share any factors with the denominator.
--
-- NB: Arithmetic on MultiRational's is quite slow, so it is helpful to memoize
-- things as much as possible when using them.

module Math.MultiRational
  ( AffineForm(..)
  , NormalizedAffineForm
  , normalizeAffineForm
  , MultiRational
  , mkMultiRationalFromAffineForms
  , inverseAffineForm
  , constMultiRational
  , evalMultiRational
  , quotRemNormalizedAffineForm
  , quotRemAffineForm
  , affineFormToPoly
  , generateV
  , vars
  ) where

import Bootstrap.Math.VectorSpace qualified as VS
import Data.Bits                  (xor)
import Data.Foldable              qualified as Foldable
import Data.Functor.Contravariant (contramap)
import Data.IntMap.Strict         qualified as IntMap
import Data.List.Extra            qualified as List
import Data.Maybe                 (fromMaybe)
import Data.MultiSet              (MultiSet)
import Data.MultiSet              qualified as MultiSet
import Data.Poly.Multi            (VMultiPoly)
import Data.Poly.Multi            qualified as Multi
import Data.Proxy                 (Proxy (..))
import Data.Store                 (Store (..))
import Data.Store.Instances       ()
import Data.Vector                qualified as Vector
import Data.Vector.Sized          qualified as Sized
import Data.Vector.Unboxed        qualified as Unboxed
import Data.Vector.Unboxed.Sized  qualified as UVec
import GHC.Generics               (Generic)
import GHC.TypeNats               (KnownNat, natVal)
import Linear.V                   (V)
import Linear.V                   qualified as LV
import Math.FreeVectUtil          (generateV)
import Math.ToMath                (showRationalStandard)

-- | A function of the form a + b.x, where b,x are vectors of length n
data AffineForm n a = MkAffineForm !(V n a) !a
  deriving (Eq, Ord, Generic)

instance (KnownNat n, Store a) => Store (AffineForm n a)

instance KnownNat n => VS.VectorSpace (AffineForm n) where
  zero = MkAffineForm VS.zero 0
  scale a (MkAffineForm c b) = MkAffineForm (VS.scale a c) (a*b)
  add (MkAffineForm c1 a1) (MkAffineForm c2 a2) = MkAffineForm (VS.add c1 c2) (a1+a2)

showAffineForm :: AffineForm n Rational -> String
showAffineForm (MkAffineForm coeffs constantTerm) =
    case signedTerms of
      [] -> "0"
      (isNeg0, t0) : ts ->
        (if isNeg0 then "-" else "") ++ t0 ++ concatMap renderTail ts
  where
    signedTerms = maybeConstTerm ++ variableTerms

    maybeConstTerm
      | constantTerm == 0 = []
      | otherwise         = [(constantTerm < 0, showRationalStandard (abs constantTerm))]

    variableTerms =
      [ (c < 0, showVarTerm (abs c) i)
      | (i, c) <- zip [1 :: Int ..] (Foldable.toList coeffs)
      , c /= 0
      ]

    showVarTerm c i
      | c == 1    = "x" ++ show i
      | otherwise = showRationalStandard c ++ " x" ++ show i

    renderTail (isNeg, term) = (if isNeg then " - " else " + ") ++ term

instance KnownNat n => Show (AffineForm n Rational) where
  show = showAffineForm

-- | An AffineForm where the leading variable has coefficient 1
newtype NormalizedAffineForm n a = MkNormalizedAffineForm (AffineForm n a)
  deriving (Eq, Ord)

deriving newtype instance (KnownNat n, Store a) => Store (NormalizedAffineForm n a)

deriving newtype instance KnownNat n => Show (NormalizedAffineForm n Rational)

unNormalized :: NormalizedAffineForm n a -> AffineForm n a
unNormalized (MkNormalizedAffineForm f) = f

normalizeAffineForm :: KnownNat n => AffineForm n Rational -> Either Rational (NormalizedAffineForm n Rational, Rational)
normalizeAffineForm f@(MkAffineForm v a) = case Foldable.find (/= 0) v of
  Just x  -> Right (MkNormalizedAffineForm $ VS.scale (1/x) f, x)
  Nothing -> Left a

vars :: (Eq a, Num a, KnownNat n) => V n (VMultiPoly n a)
vars = generateV $ \i -> Multi.monomial (basisPowers i) 1

affineFormToPoly :: (Eq a, Num a, KnownNat n) => AffineForm n a -> VMultiPoly n a
affineFormToPoly (MkAffineForm v a) = Multi.monomial zeroPowers a + sum (liftA2 (\c x -> Multi.scale zeroPowers c x) v vars)

evalAffineForm :: Num a => AffineForm n a -> V n a -> a
evalAffineForm (MkAffineForm coeffs constantTerm) point =
  constantTerm + sum (zipWith (*) (Foldable.toList coeffs) (Foldable.toList point))

evalMultiPoly :: KnownNat n => VMultiPoly n Rational -> V n Rational -> Rational
evalMultiPoly p point =
  case Sized.toSized (LV.toVector point) of
    Just sizedPoint -> Multi.eval p sizedPoint
    Nothing         -> error "evalMultiPoly: impossible vector length mismatch"

-- | Evaluate a multi-rational expression at a point.
-- Returns Nothing when at least one pole evaluates to zero.
evalMultiRational :: KnownNat n => MultiRational n -> V n Rational -> Maybe Rational
evalMultiRational r point = do
  denominator <- go (MultiSet.toOccurList r.poles) 1
  pure $ evalMultiPoly r.polynomial point / denominator
  where
    go [] acc = Just acc
    go ((nPole, occ):rest) acc =
      let poleVal = evalAffineForm (unNormalized nPole) point
       in if poleVal == 0
          then Nothing
          else go rest (acc * poleVal ^ occ)

-- | Divide by a normalized affine form.
quotRemNormalizedAffineForm :: forall n .
  VMultiPoly n Rational
  -> NormalizedAffineForm n Rational
  -> (VMultiPoly n Rational, VMultiPoly n Rational)
quotRemNormalizedAffineForm p nAff = (toPoly qFinal, toPoly rFinal)
  where
    MkAffineForm coeffs constantTerm = unNormalized nAff
    coeffList = Foldable.toList coeffs
    pivotIx =
      fromMaybe (error "quotRemNormalizedAffineForm: normalized form has no pivot coefficient") $
        List.findIndex (/= 0) coeffList
    nonZeroLinearTerms =
      [ (ix, c)
      | (ix, c) <- zip [0 :: Int ..] coeffList
      , c /= 0
      ]
    r0 = polyToMap p
    (qFinal, rFinal) = go IntMap.empty r0

    go qMap !rMap = case findReducibleTermMap pivotIx rMap of
      Nothing -> (qMap, rMap)
      Just (pow, c) ->
        let qPow = decrementPowerAt pivotIx pow
            qCoeff = c
            qMap' = addCoeff qPow qCoeff qMap
            rMap' = reduceRemainder qPow qCoeff rMap
         in go qMap' rMap'

    findReducibleTermMap ix =
      IntMap.foldr hasPivotBucket Nothing
      where
        hasPivotBucket bucket acc =
          case List.find (\(pow, c) -> c /= 0 && exponentAt ix pow > 0) bucket of
            Just x  -> Just x
            Nothing -> acc

    exponentAt ix pow = UVec.unsafeIndex pow ix

    decrementPowerAt ix pow =
      UVec.unsafeUpd pow [(ix, exponentAt ix pow - 1)]

    incrementPowerAt ix pow =
      UVec.unsafeUpd pow [(ix, exponentAt ix pow + 1)]

    reduceRemainder qPow qCoeff rMap0 =
      Foldable.foldl' subtractLinear subtractConst nonZeroLinearTerms
      where
        subtractConst
          | constantTerm == 0 = rMap0
          | otherwise = addCoeff qPow (-(qCoeff * constantTerm)) rMap0

        subtractLinear rMap (ix, coeffAtIx)
          = addCoeff (incrementPowerAt ix qPow) (-(qCoeff * coeffAtIx)) rMap

    addCoeff pow delta im
      | delta == 0 = im
      | otherwise =
          let !delta' = delta
              !k = powKey pow
           in IntMap.alter (alterBucket delta') k im
      where
        alterBucket d Nothing       = nonEmptyBucket (insertIntoBucket d [])
        alterBucket d (Just bucket) = nonEmptyBucket (insertIntoBucket d bucket)

        insertIntoBucket d [] = [(pow, d)]
        insertIntoBucket d ((pOld, cOld):xs)
          | pOld == pow =
              let !new = cOld + d
               in if new == 0 then xs else (pOld, new) : xs
          | otherwise = (pOld, cOld) : insertIntoBucket d xs

        nonEmptyBucket [] = Nothing
        nonEmptyBucket xs = Just xs

    powKey :: UVec.Vector n Word -> Int
    powKey pow = List.foldl' step 146959810 (UVec.toList pow)
      where
        step !h !w = (h * 16777619) `xor` fromIntegral w

    polyToMap = Vector.foldl' (\m (pow, c) -> addCoeff pow c m) IntMap.empty . Multi.unMultiPoly

    toPoly =
      Multi.toMultiPoly
        . Vector.fromList
        . concat
        . IntMap.elems

-- | Divide by a possibly-unnormalized affine form.
quotRemAffineForm
  :: forall n .
     KnownNat n
  => VMultiPoly n Rational
  -> AffineForm n Rational
  -> Maybe (VMultiPoly n Rational, VMultiPoly n Rational)
quotRemAffineForm p aff =
  case normalizeAffineForm aff of
    Left c
      | c == 0    -> Nothing
      | otherwise -> Just (Multi.scale zeroPowers (1 / c) p, 0)
    Right (nAff, scaleFactor) ->
      let (qN, r) = quotRemNormalizedAffineForm p nAff
       in Just (Multi.scale zeroPowers (1 / scaleFactor) qN, r)

basisPowers :: forall n . KnownNat n => Int -> UVec.Vector n Word
basisPowers ix =
  fromMaybe (error "basisPowers: impossible exponent-vector length mismatch") $
    UVec.fromList [if j == ix then 1 else 0 | j <- [0 .. dim - 1]]
  where
    dim = fromIntegral (natVal @n Proxy)

zeroPowers :: forall n . KnownNat n => UVec.Vector n Word
zeroPowers = UVec.replicate 0

-- | The terms, each as its exponents and its coefficient.
instance KnownNat n => Store (VMultiPoly n Rational) where
  size = contramap toTerms size
  poke = poke . toTerms
  peek = fmap (Multi.toMultiPoly . Vector.fromList) . traverse fromTerm =<< peek
    where
      fromTerm (exponents, c) = case UVec.toSized exponents of
        Just pow -> pure (pow, c)
        Nothing  -> fail "VMultiPoly: wrong number of exponents"

toTerms :: VMultiPoly n Rational -> [(Unboxed.Vector Word, Rational)]
toTerms p = [ (UVec.fromSized pow, c) | (pow, c) <- Vector.toList (Multi.unMultiPoly p) ]

-- | We impose the invariant that all affine forms are normalized.
data MultiRational n = MkMultiRational
  { polynomial :: VMultiPoly n Rational
  , poles      :: MultiSet (NormalizedAffineForm n Rational)
  } deriving (Eq, Ord, Generic, Store)

showPolynomial :: VMultiPoly n Rational -> String
showPolynomial p =
  case signedTerms of
    [] -> "0"
    (isNeg0, t0) : ts ->
      (if isNeg0 then "-" else "") ++ t0 ++ concatMap renderTail ts
  where
    signedTerms =
      [ (c < 0, showTerm (abs c) pow)
      | (pow, c) <- Vector.toList (Multi.unMultiPoly p)
      , c /= 0
      ]

    showTerm coeffAbs pow =
      case showMonomial pow of
        ""  -> showRationalStandard coeffAbs
        mon
          | coeffAbs == 1 -> mon
          | otherwise     -> showRationalStandard coeffAbs ++ " " ++ mon

    showMonomial pow = unwords
      [ showVarPow i e
      | (i, e) <- zip [1 :: Int ..] (UVec.toList pow)
      , e /= 0
      ]

    showVarPow i e
      | e == 1    = "x" ++ show i
      | otherwise = "x" ++ show i ++ "^" ++ show e

    renderTail (isNeg, term) = (if isNeg then " - " else " + ") ++ term

showPolesProduct :: KnownNat n => MultiSet (NormalizedAffineForm n Rational) -> String
showPolesProduct qs =
  case map showPoleFactor (MultiSet.toOccurList qs) of
    []     -> "1"
    x : xs -> x ++ concatMap (" * " ++) xs
  where
    showPoleFactor (pole, occ)
      | occ == 1  = "(" ++ show pole ++ ")"
      | otherwise = "(" ++ show pole ++ ")^" ++ show occ

nonZeroPolynomialTermCount :: VMultiPoly n Rational -> Int
nonZeroPolynomialTermCount =
  length . filter (/= 0) . map snd . Vector.toList . Multi.unMultiPoly

instance KnownNat n => Show (MultiRational n) where
  show r
    | MultiSet.null r.poles = showPolynomial r.polynomial
    | otherwise             = showNumerator r.polynomial ++ " / " ++ showDenominator r.poles
    where
      showNumerator p
        | nonZeroPolynomialTermCount p <= 1 = showPolynomial p
        | otherwise                         = "(" ++ showPolynomial p ++ ")"

      showDenominator qs = case MultiSet.toOccurList qs of
        [(pole, occ)]
          | occ == 1  -> "(" ++ show pole ++ ")"
          | otherwise -> "(" ++ show pole ++ ")^" ++ show occ
        _             -> "(" ++ showPolesProduct qs ++ ")"

-- | Smart constructor from already-normalized poles.
-- Cancels each pole occurrence when the current polynomial is divisible by it.
mkMultiRational
  :: forall n .
     KnownNat n
  => VMultiPoly n Rational
  -> MultiSet (NormalizedAffineForm n Rational)
  -> MultiRational n
mkMultiRational poly0 poles0 = MkMultiRational polyFinal polesFinal
  where
    (polyFinal, polesFinal) =
      List.foldl' step (poly0, MultiSet.empty) (MultiSet.toOccurList poles0)

    step (p, acc) (nPole, occurCount) = goOccur occurCount p acc
      where
        goOccur 0 pCur accCur = (pCur, accCur)
        goOccur k pCur accCur =
          let (q, r) = quotRemNormalizedAffineForm pCur nPole
           in if r == 0
              then goOccur (k - 1) q accCur
              else goOccur (k - 1) pCur (MultiSet.insert nPole accCur)

-- | Smart constructor from unnormalized poles.
-- Normalizes each pole, absorbs normalization scalars into the polynomial,
-- then delegates cancellation to 'mkMultiRational'.
mkMultiRationalFromAffineForms
  :: forall n .
     KnownNat n
  => VMultiPoly n Rational
  -> MultiSet (AffineForm n Rational)
  -> MultiRational n
mkMultiRationalFromAffineForms poly0 poles0 =
  mkMultiRational polyScaled normalizedPoles
  where
    (polyScaled, normalizedPoles) =
      List.foldl' normalizeStep (poly0, MultiSet.empty) (MultiSet.toOccurList poles0)

    normalizeStep (p, acc) (pole, occurCount) =
      case normalizeAffineForm pole of
        Left c
          | c == 0    -> error "mkMultiRationalFromAffineForms: encountered zero pole"
          | otherwise -> (scalePoly ((1 / c) ^ occurCount) p, acc)
        Right (nPole, scaleFactor) ->
          ( scalePoly ((1 / scaleFactor) ^ occurCount) p
          , MultiSet.insertMany nPole occurCount acc
          )

    scalePoly = Multi.scale zeroPowers

inverseAffineForm :: KnownNat n => AffineForm n Rational -> MultiRational n
inverseAffineForm f = mkMultiRationalFromAffineForms 1 (MultiSet.singleton f)

constMultiRational :: KnownNat n => Rational -> MultiRational n
constMultiRational x = MkMultiRational (Multi.monomial zeroPowers x) MultiSet.empty

-- | We know that r1.polynomial and r1.poles don't share any factors, similarly
-- for r2. So we only need to cancel factors between r1.polynomial and r2.poles,
-- similarly for r1 <-> r2. We do this using the smart constructor
-- mkMultiRational. Afterwards, we can simply combine everything.
mulMultiRational :: KnownNat n => MultiRational n -> MultiRational n -> MultiRational n
mulMultiRational r1 r2
  | isZeroMultiRational r1 = constMultiRational 0
  | isZeroMultiRational r2 = constMultiRational 0
  | Just c1 <- constantValue r1 = scaleMultiRational c1 r2
  | Just c2 <- constantValue r2 = scaleMultiRational c2 r1
  | otherwise = MkMultiRational (p1*p2) (MultiSet.union q1 q2)
  where
    MkMultiRational p1 q1 = mkMultiRational r1.polynomial r2.poles
    MkMultiRational p2 q2 = mkMultiRational r2.polynomial r1.poles

    scaleMultiRational c r
      | c == 0    = constMultiRational 0
      | c == 1    = r
      | otherwise = MkMultiRational (Multi.scale zeroPowers c r.polynomial) r.poles

isZeroMultiPoly :: VMultiPoly n Rational -> Bool
isZeroMultiPoly = Vector.all ((== 0) . snd) . Multi.unMultiPoly

isZeroMultiRational :: MultiRational n -> Bool
isZeroMultiRational = isZeroMultiPoly . (.polynomial)

-- | Canonical-polynomial check: constant iff there is at most one nonzero term,
-- and that term has zero powers.
constantValue :: MultiRational n -> Maybe Rational
constantValue r
  | not (MultiSet.null r.poles) = Nothing
  | otherwise =
      case Vector.foldl' step (0 :: Int, 0 :: Rational, True) (Multi.unMultiPoly r.polynomial) of
        (0, _, _)    -> Just 0
        (1, c, True) -> Just c
        _            -> Nothing
  where
    step (!count, !c0, !onlyZeroPow) (pow, c)
      | c == 0 = (count, c0, onlyZeroPow)
      | count == 0 = (1, c, UVec.all (== 0) pow)
      | otherwise = (2, c0, False)

-- | Add two multi-rational expressions by lifting each numerator to a common
-- denominator (multiset max-union), then normalizing/canceling.
addMultiRational :: KnownNat n => MultiRational n -> MultiRational n -> MultiRational n
addMultiRational r1 r2
  | isZeroMultiRational r1 = r2
  | isZeroMultiRational r2 = r1
  | r1.poles == r2.poles = mkMultiRational (r1.polynomial + r2.polynomial) r1.poles
  | otherwise = mkMultiRational numerator commonPoles
  where
    commonPoles = MultiSet.maxUnion r1.poles r2.poles
    extra1 = MultiSet.difference commonPoles r1.poles
    extra2 = MultiSet.difference commonPoles r2.poles

    numerator =
      r1.polynomial * polesProduct extra1 +
      r2.polynomial * polesProduct extra2

    polesProduct qs = List.foldl' go 1 (MultiSet.toOccurList qs)
      where
        go acc (nPole, occ) =
          let p = affineFormToPoly (unNormalized nPole)
           in acc * pow p occ

        pow p 1 = p
        pow p 2 = p * p
        pow p k = p ^ k

instance KnownNat n => Num (MultiRational n) where
  (+) = addMultiRational
  (*) = mulMultiRational
  negate r = MkMultiRational (negate r.polynomial) r.poles
  fromInteger i = MkMultiRational (Multi.monomial zeroPowers (fromInteger i)) MultiSet.empty
  abs = error "abs: undefined for MultiRational"
  signum = error "signum: undefined for MultiRational"
