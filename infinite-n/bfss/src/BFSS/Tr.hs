{-# LANGUAGE GeneralizedNewtypeDeriving #-}
{-# OPTIONS_GHC -fplugin=Hyperion.Static.Plugin #-}
{-# LANGUAGE DataKinds                  #-}
{-# LANGUAGE DerivingStrategies         #-}
{-# LANGUAGE NoFieldSelectors           #-}
{-# LANGUAGE OverloadedRecordDot        #-}
{-# LANGUAGE OverloadedStrings          #-}
{-# LANGUAGE PatternSynonyms            #-}
{-# LANGUAGE StaticPointers             #-}
{-# LANGUAGE TypeFamilies               #-}
{-# LANGUAGE UndecidableInstances       #-}
{-# LANGUAGE ViewPatterns               #-}

-- | This module implements memory-efficient representations of SO(9) singlet
-- single-trace operators (Tr) and multi-trace operators (MultiTr), as well as
-- SO(9) spinor single-trace operators (TrSpinor). All of these types of
-- operators are newtypes over MultiTrBits, which represents a sequence of
-- letters and a SO(9) Chain using bits inside a (Word32,Word64) pair. It is
-- important to use these more memory-efficient representations instead of 'Op'
-- because (1) algebraic manipulations become much faster because we can do very
-- quick equality and ordering checks, (2) saved files become smaller and easier
-- to write and load.
--
-- In general, our strategy is to use the packed representations Tr, MultiTr,
-- TrSpinor, expanding them into Op's only when computing cyclicity, SUSY, or
-- gauge equations. Right now, we must also expand into Op's to form a MultiTr
-- for instance in the Semigroup instance for MultiTr. This is because our
-- convention is that the ordering of terms inside MultiTrBits should coincide
-- with the Ord instance for Op, which we can only access by turning things into
-- Op's.
--
-- TODO: We could consider changing this convention, for instance making
-- it so that MultiTrBits are ordered using the Ord instance for Tr -- then we
-- could form MultiTr by joining Tr's without going through Op. This change of
-- ordering would probably not affect anything, so maybe we should do it.

module BFSS.Tr
  ( Tr(MkTr)
  , TrSpinor(MkTrSpinor)
  , MultiTr
  , OpenExpr
  , TracePolynomial
  , mkTr
  , unTr
  , idOp
  , trXX
  , trXXXX
  , trPP
  , trSpinorsFromLetters
  , trSpinorDihedralRepresentativesAtLevel
  , canonicalizeHermitian
  , opLevel
  , canonicalizeHermitianMultiTr
  , mkDoubleTr
  , multiTrFromOps
  , multiTrFromOp
  , multiTrToOps
  , multiTrToTerms
  , multiTrToTermList
  , fromSingleTr
  , toSingleTr
  , isSingleTr
  , substituteTr
  , substituteMultiTr
  , substituteTrValue
  , trLevel
  , multiTrLevel
  , scanOpsSlug
  ) where

import BFSS.Chain                   (Site (..), SiteType (SpinorTy, VectorTy),
                                     twiceVectorMetric)
import BFSS.MultiTrBits             (MultiTrBits, decodeMultiTrOps,
                                     encodeMultiTrOps, isSingleTrEncoded,
                                     joinMultiTrBits, splitMultiTrBits)
import BFSS.Op                      (Letter (..), Op (..),
                                     StringDihedralOrbit (..),
                                     hermitianConjugate, letterSiteType,
                                     nonSingletOpsFromLetters, showLetters,
                                     stringDihedralOrbitsAtLevel, stringLevel)
import Bootstrap.Math.FreeVect      (FreeVect, vec, (*^))
import Bootstrap.Math.HalfInteger   (HalfInteger)
import Bootstrap.Math.MonoidRing    (MonoidRing)
import Bootstrap.Math.MonoidRing    qualified as MonoidRing
import Control.DeepSeq              (NFData)
import Data.Aeson                   (FromJSON (..), FromJSONKey (..),
                                     ToJSON (..), ToJSONKey (..))
import Data.Binary                  (Binary)
import Data.Char                    (isDigit)
import Data.Coerce                  (coerce)
import Data.Either                  (partitionEithers)
import Data.List                    (intercalate)
import Data.Map.Strict              (Map)
import Data.Map.Strict              qualified as Map
import Data.MemoTrie                (memo)
import Data.MultiSet                (MultiSet)
import Data.MultiSet                qualified as MultiSet
import Data.Sequence                (Seq ((:<|)), pattern Empty)
import Data.Sequence                qualified as Seq
import Data.Set                     (Set)
import Data.Set                     qualified as Set
import Data.Store                   (Store)
import Hyperion                     (Static (..))
import Hyperion.OsString            (OsString)
import Hyperion.Util.ToPath         (hashBasePath)
import Math.Bn.Representation       (Vector (..))
import Math.Bn.Spinor               (Spinor (..))
import Math.ToMath                  (ToMath (..))
import Text.ParserCombinators.ReadP (ReadP, char, choice, munch1, readP_to_S,
                                     sepBy1, skipSpaces, string)

newtype MultiTr = MkMultiTrEncoded MultiTrBits
  deriving newtype (Eq, Ord, Binary, Store, NFData, Static Binary)

instance ToJSON MultiTr where
  toJSON = toJSON . multiTrToOps

instance FromJSON MultiTr where
  parseJSON = fmap multiTrFromOps . parseJSON

-- | Note that encodeMultiTrOps automatically filters out (MkOp Empty Empty)
multiTrFromOps :: MultiSet Op -> MultiTr
multiTrFromOps = MkMultiTrEncoded . encodeMultiTrOps

-- | This may produce the identity operator or a single-trace.
multiTrFromOp :: Op -> MultiTr
multiTrFromOp = multiTrFromOps . MultiSet.singleton

multiTrToOps :: MultiTr -> MultiSet Op
multiTrToOps (MkMultiTrEncoded encoded) = decodeMultiTrOps encoded

-- | For joining Tr's into a MultiTr, we cannot just join the bits together
-- because our convention is that the ordering of the Tr's inside the MultiTr
-- should match the ordering determined by MultiSet Op in the constructor
-- multiTrFromOps. The only way to get that ordering is to use multiTrFromOps.
multiTrFromTerms :: MultiSet Tr -> MultiTr
multiTrFromTerms = multiTrFromOps . MultiSet.map unTr

-- | We have special cases for the identity operator and for single traces so
-- that multiTrToTerms is fast in those cases. If we have an actual multi-trace,
-- then we can split it using splitMultiTrBits.
multiTrToTermList :: MultiTr -> [Tr]
multiTrToTermList mtr@(MkMultiTrEncoded encoded)
  | mtr == idOp               = []
  | Just tr <- toSingleTr mtr = [tr]
  | otherwise                 = map MkTrEncoded $ splitMultiTrBits encoded

multiTrToTerms :: MultiTr -> MultiSet Tr
multiTrToTerms = MultiSet.fromList . multiTrToTermList

pattern MultiTrTerms :: MultiSet Tr -> MultiTr
pattern MultiTrTerms terms <- (multiTrToTerms -> terms) where
  MultiTrTerms terms = multiTrFromTerms terms
{-# COMPLETE MultiTrTerms #-}

instance Show MultiTr where
  show (MultiTrTerms terms)
    | MultiSet.null terms = "1"
    | otherwise = intercalate "*" $ do
        (tr, multiplicity) <- MultiSet.toOccurList terms
        pure $
          if multiplicity == 1
            then toMath tr
            else toMath tr <> "^" <> show multiplicity

instance ToMath MultiTr

-- | As mentioned above, we expand into 'Op's in order to get the right ordering
-- convention.
instance Semigroup MultiTr where
  mtr1 <> mtr2
    | mtr1 == idOp = mtr2
    | mtr2 == idOp = mtr1
    | otherwise = multiTrFromOps (multiTrToOps mtr1 <> multiTrToOps mtr2)

instance Monoid MultiTr where
  mempty = multiTrFromOps MultiSet.empty

newtype Tr = MkTrEncoded MultiTrBits
  deriving newtype (Eq, Ord, Binary, Store, ToJSONKey, FromJSONKey, NFData)

instance ToJSON Tr where
  toJSON = toJSON . unTr

instance FromJSON Tr where
  parseJSON = fmap mkTr . parseJSON

mkTr :: Op -> Tr
mkTr (MkOp Empty _) = error "Don't use Tr for the identity operator -- use MultiTr"
mkTr op = MkTrEncoded . encodeMultiTrOps . MultiSet.singleton $ op

unTr :: Tr -> Op
unTr (MkTrEncoded encoded) = case MultiSet.toList (decodeMultiTrOps encoded) of
  [op] -> op
  _    -> error "Bad encoded Tr"

pattern MkTr :: Op -> Tr
pattern MkTr op <- (unTr -> op) where
  MkTr op = mkTr op
{-# COMPLETE MkTr #-}

instance Show Tr where
  show (MkTr op) = toMath op

instance Read Tr where
  readsPrec _ = readP_to_S (skipSpaces *> trParser <* skipSpaces)
    where
      trParser :: ReadP Tr
      trParser = do
        _ <- string "tr["
        (letters, sites) <- unzip <$> sepBy1 trTermParser (char ',')
        _ <- char ']'
        pure $ mkTr $ MkOp (Seq.fromList letters) (Seq.fromList sites)

      trTermParser :: ReadP (Letter, Site)
      trTermParser = do
        letter <- letterParser
        i <- char '[' *> intParser <* char ']'
        pure (letter, mkSite letter i)

      letterParser :: ReadP Letter
      letterParser = choice
        [ P <$ char 'P'
        , X <$ char 'X'
        , Ψ <$ char 'Ψ'
        ]

      intParser :: ReadP Int
      intParser = read <$> ((++) <$> signParser <*> munch1 isDigit)

      signParser :: ReadP String
      signParser = choice
        [ "-" <$ char '-'
        , "+" <$ char '+'
        , pure ""
        ]

      mkSite :: Letter -> Int -> Site
      mkSite letter i = case letterSiteType letter of
        VectorTy | -4 <= i && i <= 4  -> VectorSite (MkVector i)
        SpinorTy | 1 <= i  && i <= 16 -> SpinorSite (MkSpinor i)
        ty -> error $ "mkSite: integer out of bounds: " <> show (ty, i)

instance ToMath Tr

idOp :: MultiTr
idOp = mempty

trXX :: Tr
trXX = MkTr (MkOp (Seq.fromList [X, X]) twiceVectorMetric)

trPP :: Tr
trPP = MkTr (MkOp (Seq.fromList [P, P]) twiceVectorMetric)

-- tr[X[1], X[-1], X[1], X[-1]
trXXXX :: Tr
trXXXX = MkTr $ MkOp (Seq.fromList [X,X,X,X]) $ Seq.fromList $ map (VectorSite . MkVector) [1, -1, 1, -1]

fromSingleTr :: Tr -> MultiTr
fromSingleTr = coerce

toSingleTr :: MultiTr -> Maybe Tr
toSingleTr (MkMultiTrEncoded encoded)
  | isSingleTrEncoded encoded = Just (MkTrEncoded encoded)
  | otherwise                 = Nothing

isSingleTr :: MultiTr -> Bool
isSingleTr (MkMultiTrEncoded encoded) = isSingleTrEncoded encoded

newtype TrSpinor = MkTrSpinorEncoded MultiTrBits
  deriving newtype (Eq, Ord, Binary, Store, NFData, ToJSON)

-- | We add a dummy Ψ letter to pair with the open spinor index (which is always
-- at the beginning of the chain).
mkTrSpinor :: Op -> TrSpinor
mkTrSpinor (MkOp letters chain) = MkTrSpinorEncoded $
  encodeMultiTrOps $ MultiSet.singleton (MkOp (Ψ :<| letters) chain)

unTrSpinor :: TrSpinor -> Op
unTrSpinor (MkTrSpinorEncoded encoded) = case MultiSet.toList (decodeMultiTrOps encoded) of
  [MkOp (Ψ :<| letters) chain] -> MkOp letters chain
  _                            -> error "Bad encoded TrSpinor"

pattern MkTrSpinor :: Op -> TrSpinor
pattern MkTrSpinor op <- (unTrSpinor -> op) where
  MkTrSpinor op = mkTrSpinor op
{-# COMPLETE MkTrSpinor #-}

instance Show TrSpinor where
  show (MkTrSpinor (MkOp letters (SpinorSite s :<| chain))) =
    "tr[" <> show s <> "," <> showLetters letters chain <> "]"
  show _ = error "Unexpected number of sites"

instance ToMath TrSpinor

trSpinorsFromLetters :: Seq Letter -> [TrSpinor]
trSpinorsFromLetters = map MkTrSpinor . nonSingletOpsFromLetters (SpinorTy :<| Empty)

trSpinorDihedralRepresentativesAtLevel :: HalfInteger -> Set TrSpinor
trSpinorDihedralRepresentativesAtLevel = memo $
  foldMap (Set.fromList . trSpinorsFromLetters . (.representative)) . stringDihedralOrbitsAtLevel

-- | An operator and its hermitian conjugate have the same expectation
-- value (up to the sign 'hermitianConjugate' gives). This is the smaller of
-- the two with its sign, and 'Nothing' if the operator is minus its own
-- conjugate, so that it vanishes.
canonicalizeHermitianOp :: Op -> Maybe (Op, Rational)
canonicalizeHermitianOp op = case hermitianConjugate op of
  (op', -1) | op' == op -> Nothing
  opConj@(op', _)
    | op > op'  -> Just opConj
    | otherwise -> Just (op,1)

canonicalizeHermitian :: Tr -> FreeVect Tr Rational
canonicalizeHermitian (MkTr op) = case canonicalizeHermitianOp op of
  Nothing           -> 0
  Just (op', coeff) -> coeff *^ vec (MkTr op')

canonicalizeHermitianMultiTr :: MultiTr -> FreeVect MultiTr Rational
canonicalizeHermitianMultiTr mtr =
  case fmap unzip (mapM canonicalizeHermitianOp ops) of
    Nothing -> 0
    Just (ops', coeffs) ->
      product coeffs *^
      vec (multiTrFromOps $ MultiSet.fromList ops')
  where
    ops = MultiSet.toList $ multiTrToOps mtr

-- | A sum of products of closed traces times one operator with open SO(9)
-- indices: a vector of a positivity block.
type OpenExpr = FreeVect (MultiTr, Op) Rational

-- | A polynomial in single traces. An expectation value written in the free
-- ones is of this form.
type TracePolynomial = MonoidRing MultiTr Rational

mkDoubleTr :: Op -> Op -> MultiTr
mkDoubleTr op1 op2 = multiTrFromOps $ MultiSet.fromList [op1, op2]

-- | Special cases for the identity operator and single traces
substituteMultiTr :: (Num k, Eq k) => Map Tr (MonoidRing MultiTr k) -> MultiTr -> MonoidRing MultiTr k
substituteMultiTr subst mtr
  | mtr == idOp               = MonoidRing.monomial idOp
  | Just tr <- toSingleTr mtr = substituteTr subst tr
  | otherwise = product $ map (substituteTr subst) (multiTrToTermList mtr)

substituteTr :: (Num k, Eq k) => Map Tr (MonoidRing MultiTr k) -> Tr -> MonoidRing MultiTr k
substituteTr subst tr =
  Map.findWithDefault (MonoidRing.monomial (fromSingleTr tr)) tr subst

-- | In cases where we know the 'Tr's are ordered according to the Ord instance
-- for 'Op', we can just join them together. This is marked as unsafe because the
-- ordering requirement must be guaranteed by the caller.
unsafeJoinTrs :: [Tr] -> MultiTr
unsafeJoinTrs = coerce joinMultiTrBits

-- | Substitute single-trace values from the given substitution map, returning a
-- MultiTr and a coefficient. Note that we can use multiTrToTermList and
-- unsafeJoinTrs because the ordering of the Tr's is preserved.
substituteTrValue :: Num a => Map Tr a -> MultiTr -> (MultiTr, a)
substituteTrValue subst mtr = (unsafeJoinTrs remainingTrs, product coeffs)
  where
    (remainingTrs, coeffs) = partitionEithers $ map substTr $ multiTrToTermList mtr
    substTr tr = case Map.lookup tr subst of
      Just value -> Right value
      Nothing    -> Left tr

opLevel :: Op -> HalfInteger
opLevel (MkOp letters _) = stringLevel letters

-- | TODO: It is possible to compute this directly from the encoded value, but
-- probably not worth it.
trLevel :: Tr -> HalfInteger
trLevel = opLevel . unTr

multiTrLevel :: MultiTr -> HalfInteger
multiTrLevel = sum . map opLevel . MultiSet.toList . multiTrToOps

-- | A name for scan operators, for paths. It is made from the operators, so
-- that files made for different ones never share a path.
scanOpsSlug :: [Tr] -> OsString
scanOpsSlug = hashBasePath "scan_ops"
