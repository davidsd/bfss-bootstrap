{-# LANGUAGE DataKinds                  #-}
{-# LANGUAGE DeriveAnyClass             #-}
{-# LANGUAGE DerivingStrategies         #-}
{-# LANGUAGE GeneralizedNewtypeDeriving #-}
{-# LANGUAGE LambdaCase                 #-}
{-# LANGUAGE NoFieldSelectors           #-}
{-# LANGUAGE OverloadedRecordDot        #-}
{-# LANGUAGE PatternSynonyms            #-}
{-# LANGUAGE TypeFamilies               #-}
{-# LANGUAGE UndecidableInstances       #-}

-- | Operators: strings of the letters P, X and Ψ, matrices all, with an SO(9)
-- structure for the letters' indices ("BFSS.Chain"). An 'Op' with a closed
-- chain is a singlet: it may stand in a trace, or be a matrix-valued operator
-- of weight zero. With an open chain it is a matrix-valued operator in another
-- SO(9) irrep. The module lists the operators of
-- a level, where P has level 2, Ψ 3/2 and X 1.
module BFSS.Op
  ( Letter(..)
  , showLetters
  , Op(..)
  , letterLevel
  , stringLevel
  , letterSiteType
  , nonSingletOpsFromLetters
  , openOpsFromLetters
  , singletOpsFromLetters
  , countSingletOps
  , singletOpsAtLevel
  , stringsAtLevel
  , openOpsAtLevel
  , openOpsUpToLevel
  , stringCyclicOrbit
  , StringDihedralOrbit (..)
  , orbitSlug
  , stringDihedralOrbit
  , stringDihedralOrbitsAtLevel
  , hermitianConjugate
  ) where

import BFSS.Chain                 (Chain, Site (..), SiteType (..),
                                   admissibleClosedChains,
                                   countAdmissibleClosedChains,
                                   admissibleOpenChainsMap, conjugateChain)
import BFSS.Orphans               ()
import BFSS.Util                  (countSeq)
import Bootstrap.Math.FreeVect    qualified as FreeVect
import Bootstrap.Math.HalfInteger (HalfInteger (..))
import Data.Aeson                 (FromJSON, FromJSONKey, ToJSON, ToJSONKey)
import Data.Binary                (Binary)
import Data.Foldable              qualified as Foldable
import Data.List                  (intercalate)
import Data.List.Extra            qualified as List
import Data.Map                   (Map)
import Data.Map.Strict            qualified as Map
import Data.MemoTrie              (memo)
import Data.Ord                   (comparing)
import Data.Sequence              (Seq ((:<|)), pattern (:|>), pattern Empty)
import Data.Sequence              qualified as Seq
import Data.Set                   (Set)
import Data.Set                   qualified as Set
import Data.String                (fromString)
import GHC.Generics               (Generic)
import Hyperion.OsString          (OsString)
import Math.Bn.Representation     (Vector (..))
import Math.Bn.Spinor             (Spinor (..))
import Math.Bn.Weight             (Weight)
import Math.ToMath                (ToMath (..))

-- | Alphabetical ordering to match Mathematica's ordering
data Letter = P | X | Ψ
  deriving (Eq, Ord, Show, Enum, Bounded, Generic, Binary, ToMath, ToJSON, FromJSON)

letterSiteType :: Letter -> SiteType
letterSiteType = \case
  P -> VectorTy
  X -> VectorTy
  Ψ -> SpinorTy

letterLevel :: Letter -> HalfInteger
letterLevel = \case
  P -> 2
  X -> 1
  Ψ -> 3/2

-- | The level of a string of letters.
stringLevel :: Seq Letter -> HalfInteger
stringLevel = sum . fmap letterLevel

-- | A string of letters and a chain with one site for each letter: a closed
-- trace, or an open operator. An open operator with a spinor index of its
-- own ('BFSS.Susy.OpOpenSpinor', 'BFSS.Tr.TrSpinor') has one more site for it.
data Op = MkOp (Seq Letter) Chain
  deriving (Eq, Show, Generic, Binary, ToJSON, FromJSON, ToJSONKey, FromJSONKey)

-- | This Ord instance is designed to reproduce Mathematica's ordering. It is
-- used in canonicalizeHermitian and solveKinematicEquationGroup.
--
-- Note that 'BFSS.DynamicalSolution' uses an ordering of its own.
instance Ord Op where
  compare = comparing compareKey
    where
      compareKey (MkOp fields chain) = (fields, chainCompareKey chain)
      chainCompareKey = fmap siteCompareKey
      siteCompareKey (SpinorSite (MkSpinor i)) = i
      siteCompareKey (VectorSite (MkVector i))
        | i < 0     = -i + 4
        | otherwise = i

-- | For simplicity, we write the Op in compressed form. This doesn't work for
-- Ops with dangling indices, by the way.
instance ToMath Op where
  toMath (MkOp letters chain) = "tr[" <> showLetters letters chain <> "]"

-- | Letters, each with the index of its site, such as @X[1],X[-1]@.
showLetters :: Seq Letter -> Chain -> String
showLetters letters chain = intercalate "," $ do
  (letter, site) <- zip (Foldable.toList letters) (Foldable.toList chain)
  pure $ toMath letter <> "[" <> show (siteIndex site) <> "]"
  where
    siteIndex (VectorSite (MkVector i)) = i
    siteIndex (SpinorSite (MkSpinor i)) = i

-- | Operators with open indices given by initSites
nonSingletOpsFromLetters :: Seq SiteType -> Seq Letter -> [Op]
nonSingletOpsFromLetters initSites letters  =
  map (MkOp letters)
  (admissibleClosedChains (initSites <> fmap letterSiteType letters))

--  admissibleOpenChainsMap :: Seq SiteType -> Map (Weight 4) [Chain]
openOpsFromLetters :: Seq Letter -> Map (Weight 4) [Op]
openOpsFromLetters letters =
  map (MkOp letters) <$>
  admissibleOpenChainsMap (fmap letterSiteType letters)

stringsAtLevel :: HalfInteger -> [Seq Letter]
stringsAtLevel = memo $ \case
  0             -> [Empty]
  level
    | level < 0 -> []
    | otherwise -> do
      letter <- List.enumerate
      map (letter :<|) (stringsAtLevel (level - letterLevel letter))

openOpsAtLevel :: HalfInteger -> Map (Weight 4) [Op]
openOpsAtLevel = memo $ Map.unionsWith (<>) . map openOpsFromLetters . stringsAtLevel

openOpsUpToLevel :: HalfInteger -> Map (Weight 4) [Op]
openOpsUpToLevel levelMax =
  Map.unionsWith (<>)
  [openOpsAtLevel level | level <- [0,1/2 .. levelMax]]

stringCyclicOrbit :: Seq Letter -> Set (Seq Letter)
stringCyclicOrbit letters = Set.fromList $
  take (Seq.length letters) (iterate rotateLeft letters)
  where
    rotateLeft Empty      = Empty
    rotateLeft (x :<| xs) = xs :|> x

-- | The strings a string can be rotated or reversed into: the members of
-- its dihedral orbit.
rotationsAndReversals :: Seq Letter -> Set (Seq Letter)
rotationsAndReversals letters =
  stringCyclicOrbit letters <>
  stringCyclicOrbit (Seq.reverse letters)

-- | An orbit of letter strings under rotations and reversals (the dihedral
-- group of the cycle), named by its representative, the smallest string in
-- it. Build one with 'stringDihedralOrbit', so that the field is always the
-- representative.
newtype StringDihedralOrbit = MkStringDihedralOrbit { representative :: Seq Letter }
  deriving newtype (Eq, Ord, Show, Binary, ToJSON)

-- | The orbit's representative string spelled for a path: P, X, and F for
-- the fermion.
orbitSlug :: StringDihedralOrbit -> OsString
orbitSlug orbit = fromString (concatMap letterName orbit.representative)
  where
    letterName letter = case letter of
      P -> "P"
      X -> "X"
      Ψ -> "F"

-- | The orbit a string belongs to.
stringDihedralOrbit :: Seq Letter -> StringDihedralOrbit
stringDihedralOrbit = MkStringDihedralOrbit . Set.findMin . rotationsAndReversals

-- | The orbits of the non-empty strings at a level.
stringDihedralOrbitsAtLevel :: HalfInteger -> Set StringDihedralOrbit
stringDihedralOrbitsAtLevel = memo $
  Set.fromList . map stringDihedralOrbit . filter (not . Seq.null) . stringsAtLevel

singletOpsFromLetters :: Seq Letter -> [Op]
singletOpsFromLetters letters =
  map (MkOp letters)
  (admissibleClosedChains (fmap letterSiteType letters))

-- | How many singlet operators a string has, without building them
-- ('BFSS.Chain.countAdmissibleClosedChains'). The same for every rotation
-- and for the reversal of the string, since the count is the number of
-- invariants in the tensor product of the letters' representations.
countSingletOps :: Seq Letter -> Integer
countSingletOps = countAdmissibleClosedChains . fmap letterSiteType

singletOpsAtLevel :: HalfInteger -> Set Op
singletOpsAtLevel = memo $ foldMap (Set.fromList . singletOpsFromLetters) . stringsAtLevel

----------- Hermitian conjugation/time reversal -----------

-- | The conjugate of an Op in terms of an Op and its coefficient (+-1)
hermitianConjugate :: Op -> (Op, Rational)
hermitianConjugate (MkOp fields chain) = case FreeVect.toList (conjugateChain chain) of
  [(chain', coeff)] -> (MkOp (Seq.reverse fields) chain', (-1)^pCount * coeff)
  _                 -> error "Unexpected result from conjugateChain"
  where
    pCount = countSeq (== P) fields
