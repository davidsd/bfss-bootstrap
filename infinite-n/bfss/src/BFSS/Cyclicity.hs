{-# LANGUAGE DataKinds                  #-}
{-# LANGUAGE DerivingStrategies         #-}
{-# LANGUAGE GeneralizedNewtypeDeriving #-}
{-# LANGUAGE LambdaCase                 #-}
{-# LANGUAGE NoFieldSelectors           #-}
{-# LANGUAGE OverloadedRecordDot        #-}
{-# LANGUAGE PatternSynonyms            #-}

-- | The cyclicity of the trace. Moving the first letter of a trace to its end
-- moves it past every other letter as an operator, and each (anti)commutator
-- cuts the trace into two. At infinite N this gives an exact relation between
-- two single traces and products of shorter ones: 'cyclicityEquation', one of
-- the kinematic relations ("BFSS.KinematicSolution").
module BFSS.Cyclicity
  ( commutatorConstant
  , cyclicity
  , cyclicityEquation
  , cyclicityEquationGroup
  ) where

import BFSS.Chain              (Struct, chainWeight, contractSites, swapSites)
import BFSS.Op                 (Letter (..), Op (..), singletOpsFromLetters,
                                stringCyclicOrbit)
import BFSS.Tr                 (MultiTr, Tr (..), canonicalizeHermitian,
                                canonicalizeHermitianMultiTr, mkDoubleTr)
import BFSS.Util               (mapTerms)
import Bootstrap.Math.FreeVect (FreeVect, mapBasis, vec, (*^))
import Control.Monad.Writer    (Writer, runWriter, tell)
import Data.Map.Strict         (Map)
import Data.Map.Strict         qualified as Map
import Data.Monoid             (Sum (..))
import Data.Sequence           (Seq ((:<|)), pattern (:|>), pattern Empty)
import Data.Sequence           qualified as Seq
import Data.Set                qualified as Set

-- | The c-number left behind when the first letter is moved rightwards past
-- the second: @A B = B A + c@ for bosons, @A B = -B A + c@ for two fermions,
-- with the letter P standing for -iP so that everything is real. 'Nothing'
-- when the two letters commute.
commutatorConstant :: Letter -> Letter -> Maybe Rational
commutatorConstant = \cases
  X P -> Just 1
  P X -> Just (-1)
  Ψ Ψ -> Just 1
  _ _ -> Nothing

type DoubleTrSum = Sum (FreeVect MultiTr Rational)

cyclicity :: Op -> (FreeVect Tr Rational, FreeVect MultiTr Rational)
cyclicity op@(MkOp Empty         _) = (vec (MkTr op), 0)
cyclicity op@(MkOp (_ :<| Empty) _) = (vec (MkTr op), 0)
cyclicity (MkOp (firstLetter :<| secondLetter :<| rest) chain) =
  (singleTraceTerms, doubleTrTerms)
  where
    singleTraceTerms =
      (if firstLetter == Ψ then -1 else 1) *^
      mapBasis (MkTr . MkOp ((secondLetter :<| rest) :|> firstLetter)) cyclStruct

    (cyclStruct, Sum doubleTrTerms) =
      runWriter $
      go Empty (1, secondLetter, 1) rest (vec chain)

    commuteSign letter =
      if firstLetter == Ψ && letter == Ψ
      then -1
      else 1

    go :: Seq Letter -> (Int, Letter, Rational) -> Seq Letter -> Struct -> Writer DoubleTrSum Struct
    go lettersL (i, letter, fermionSign) lettersR struct = do
      let
        toDoubleTr ch = case Seq.splitAt (i-1) ch of
          (chainL, chainR)
            | chainWeight chainL == 0
            , chainWeight chainR == 0
            -> vec (mkDoubleTr (MkOp lettersL chainL) (MkOp lettersR chainR))
          _ -> 0
        struct' = mapTerms (swapSites (i-1)) struct
      tell $ Sum $
        case commutatorConstant firstLetter letter of
          Nothing -> 0
          Just coeff ->
            (coeff*fermionSign) *^
            mapTerms toDoubleTr
            (mapTerms (contractSites (i-1)) struct)
      case lettersR of
        Empty -> pure struct'
        letter' :<| lettersR' ->
          go (lettersL :|> letter) (i+1, letter', fermionSign * commuteSign letter) lettersR' struct'

cyclicityEquation :: Op -> FreeVect (Either Tr MultiTr) Rational
cyclicityEquation op =
  mapBasis Left  (mapTerms canonicalizeHermitian (vec (MkTr op) - op')) -
  mapBasis Right (mapTerms canonicalizeHermitianMultiTr doubleTr')
  where
    (op', doubleTr') = cyclicity op

cyclicityEquationGroup :: Seq Letter -> Map Tr (FreeVect (Either Tr MultiTr) Rational)
cyclicityEquationGroup letters = Map.fromList $ do
  letters' <- Set.toList $ stringCyclicOrbit letters
  op <- singletOpsFromLetters letters'
  pure (MkTr op, cyclicityEquation op)
