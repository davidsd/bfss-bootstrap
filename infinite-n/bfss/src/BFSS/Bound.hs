{-# LANGUAGE ScopedTypeVariables #-}
{-# LANGUAGE DeriveAnyClass        #-}
{-# LANGUAGE DerivingStrategies    #-}
{-# LANGUAGE DuplicateRecordFields #-}
{-# LANGUAGE NoFieldSelectors      #-}
{-# LANGUAGE OverloadedRecordDot   #-}
{-# LANGUAGE OverloadedStrings     #-}

-- | From the polynomial SDP of a level to a bound: values for the scan
-- operators, the relaxation block for the multi-trace terms, and the
-- objective. "BFSS.Bound.Problem" puts them together.
module BFSS.Bound
  ( ObjectiveTerm (..)
    -- * Substitution
  , IndexSubstitution (..)
  , trSubstitutionToIndexSubstitution
  , substituteIndices
  , RelaxationBlock (..)
  , relaxationBlock
  , objectiveVector
  ) where

import BFSS.PolySdp.Format          (PolySdpInfo (..), TermIndex (..),
                                     listToIndexMap)
import BFSS.Tr                      (MultiTr, Tr, fromSingleTr,
                                     multiTrToTerms, substituteTrValue)
import BFSS.Util                    (mapTerms)
import Bootstrap.Math.FreeVect      (FreeVect, (*^))
import Bootstrap.Math.FreeVect      qualified as FreeVect
import Data.Aeson                   (FromJSON (..), FromJSONKey (..),
                                     ToJSON (..), ToJSONKey (..))
import Data.Binary                  (Binary)
import Data.Map.Strict              (Map)
import Data.Map.Strict              qualified as Map
import Data.Maybe                   (mapMaybe)
import Data.MultiSet                qualified as MultiSet
import Data.Set                     qualified as Set
import GHC.Generics                 (Generic)

---------------- The bound ------------------

data ObjectiveTerm = ObjTr Tr | ObjMatrixTrace
  deriving (Eq, Ord, Show, Generic, Binary, ToJSON, FromJSON, ToJSONKey, FromJSONKey)

---------------- Substitution ------------------
--
-- A value for a scan operator turns every term into a number times another
-- term.

newtype IndexSubstitution = MkIndexSubstitution (Map TermIndex (FreeVect TermIndex Rational))

-- | The substitution of the values, and the terms that are left.
trSubstitutionToIndexSubstitution
  :: Map Tr Rational
  -> PolySdpInfo
  -> (IndexSubstitution, [MultiTr])
trSubstitutionToIndexSubstitution values info =
  (MkIndexSubstitution termReplaceIndexMap, newTermsList)
  where
    termReplaceMap :: Map TermIndex (MultiTr, Rational)
    termReplaceMap = Map.fromList $ do
      (term, i) <- zip info.terms [0 ..]
      pure (i, substituteTrValue values term)

    newTermsList :: [MultiTr]
    newTermsList = Set.toList $ Set.fromList $ map fst $ Map.elems termReplaceMap

    newTermToIndexMap :: Map MultiTr TermIndex
    newTermToIndexMap = listToIndexMap newTermsList

    termReplaceIndexMap :: Map TermIndex (FreeVect TermIndex Rational)
    termReplaceIndexMap = Map.map (\(t,c) -> FreeVect.singleton (newTermToIndexMap Map.! t) c) termReplaceMap

substituteIndices :: IndexSubstitution -> FreeVect TermIndex Rational -> FreeVect TermIndex Rational
substituteIndices (MkIndexSubstitution indexSubst) = mapTerms (indexSubst Map.!)

-- | The block that relaxes the products of traces: a term for each row and
-- column on and above the diagonal, counted from 1.
data RelaxationBlock = MkRelaxationBlock
  { size    :: Int
  , entries :: Map (Int, Int) TermIndex
  }

-- | The relaxation block of the terms, 'Nothing' if the square of no trace
-- is among them.
--
-- At infinite N the expectation value of a product of traces is the product of
-- the expectation values, so with x the vector of 1 and the single traces,
-- the matrix of the products is x x^T. That is not a convex condition. We
-- keep the consequence that is: the matrix with entries @<tr A tr B>@, whose
-- first row is @(1, <tr A>, ...)@, is positive semidefinite.
--
-- A trace has a row if its square is among the terms. A product of two others
-- is then not tied to its factors, and neither is anything else that this
-- leaves out: a bound is weaker for it, never wrong. A value for a trace gives
-- back the true condition for its products.
relaxationBlock :: [MultiTr] -> Maybe RelaxationBlock
relaxationBlock terms
  | null squareRoots = Nothing
  | otherwise = Just MkRelaxationBlock
      { size    = length vector
      , entries = Map.fromList
          [ ((i, j), indexOf (term1 <> term2))
          | (i, term1) <- zip [1 ..] vector
          , (j, term2) <- zip [1 ..] vector
          , i <= j ]
      }
  where
    toDoubleTr :: MultiTr -> Maybe [Tr]
    toDoubleTr mtr = case MultiSet.toList (multiTrToTerms mtr) of
      []       -> Nothing
      [_]      -> Nothing
      ts@[_,_] -> Just ts
      -- TODO: Handle relaxation matrices for higher traces
      _        -> error $ "Encountered triple trace or higher: " <> show mtr

    -- The single-traces whose squares are in terms. (For now, only
    -- double-traces are allowed.)
    squareRoots = Set.toList $ Set.fromList [ a | [a, b] <- mapMaybe toDoubleTr terms, a == b ]
    vector = mempty : map fromSingleTr squareRoots

    indices = listToIndexMap terms
    -- We throw an error if an element is not among the terms, since such a
    -- case should probably be looked at in person.
    indexOf term = case Map.lookup term indices of
      Just index -> index
      Nothing    -> error $ "Relaxation matrix element is not present in terms: " <> show term

-- | The constant of the objective and the coefficients of the terms after
-- the identity. For now, we only allow an objective that depends on
-- single-traces. I don't think we'll ever need multi-traces here. The result
-- is 'Left' with an operator of the objective that is not among the terms.
objectiveVector
  :: FreeVect ObjectiveTerm Rational
  -> FreeVect TermIndex Rational
  -> [MultiTr]
  -> Either Tr (Rational, [Rational])
objectiveVector obj matrixTrace terms = do
  objExprMap <- FreeVect.toMap . sum <$> traverse toTermIndexExpr (FreeVect.toList obj)
  let coefficient i = Map.findWithDefault 0 (MkTermIndex i) objExprMap
  pure (coefficient 0, map coefficient [1 .. length (drop 1 terms)])
  where
    toTermIndexMap = listToIndexMap terms
    toTermIndexExpr (ObjMatrixTrace, coeff) = Right (coeff *^ matrixTrace)
    toTermIndexExpr (ObjTr tr, coeff) =
      maybe (Left tr) (\i -> Right (FreeVect.singleton i coeff)) (Map.lookup (fromSingleTr tr) toTermIndexMap)
