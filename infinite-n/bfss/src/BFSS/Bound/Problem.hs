{-# LANGUAGE DerivingStrategies  #-}
{-# LANGUAGE LambdaCase          #-}
{-# LANGUAGE NoFieldSelectors    #-}
{-# LANGUAGE OverloadedRecordDot #-}
{-# LANGUAGE OverloadedStrings   #-}

-- | A bound ("BFSS.Bound") as the exact semidefinite program that
-- "ExactFR" reduces:
--
-- > minimize  sum_k c_k x_k
-- > such that  F_0 + sum_k x_k F_k is positive semidefinite,
--
-- where the x_k are the expectation values that are left once the scan
-- operators have their values, and F_0 is the part of the positivity
-- matrices that depends on none of them. Every number is a fraction. This
-- is the only module that knows both forms.
module BFSS.Bound.Problem
  ( boundProblem
  , BoundProblemError (..)
  ) where

import BFSS.Bound                   (ObjectiveTerm, RelaxationBlock (..),
                                     objectiveVector, relaxationBlock,
                                     substituteIndices,
                                     trSubstitutionToIndexSubstitution)
import BFSS.PolySdp                 (positiveMatrixTypeSlug)
import BFSS.PolySdp.Format          (PolySdpChunk (..), PolySdpInfo (..),
                                     TermIndex (..))
import BFSS.Tr                      (Tr)
import Bootstrap.Math.FreeVect      (FreeVect)
import Bootstrap.Math.FreeVect      qualified as FreeVect
import Control.Exception            (Exception (..))
import Control.Monad                (unless)
import Data.Bifunctor               (first)
import Data.IntMap.Strict           (IntMap)
import Data.IntMap.Strict           qualified as IntMap
import Data.Map.Strict              (Map)
import Data.Map.Strict              qualified as Map
import Data.Text                    (Text)
import Data.Text                    qualified as Text
import Data.Vector                  qualified as Vector
import ExactFR                      (Block, Entry (..), Problem, ProblemError,
                                     mkBlock, mkProblem)
import Hyperion.OsString            qualified as OsString

data BoundProblemError
  = -- | The polynomial SDP has no such expectation value, for example because
    -- the dynamical equations express it by others.
    ObjectiveNotAVariable Tr
  | -- | The first term of the SDP is not the identity.
    NoIdentity
  | NotAProblem ProblemError
  deriving stock Show

instance Exception BoundProblemError where
  displayException = \case
    ObjectiveNotAVariable tr -> "The objective has " <> show tr <> ", which is not a variable of the SDP."
    NoIdentity               -> "The first term of the SDP is not the identity."
    NotAProblem problem      -> displayException problem

-- | The program that minimizes the objective, from the info and the chunks
-- of a polynomial SDP and the values of the scan operators. It includes the
-- relaxation block of the multi-trace terms that are left. The variables are named by their
-- expectation values and the blocks by their symmetry type.
boundProblem
  :: FreeVect ObjectiveTerm Rational
  -> Map Tr Rational
  -> PolySdpInfo
  -> [PolySdpChunk]
  -> Either BoundProblemError Problem
boundProblem objectiveTerms scanValues info chunks = do
  unless (take 1 terms == [mempty]) $ Left NoIdentity
  (constant, objective) <- first ObjectiveNotAVariable (objectiveVector objectiveTerms matrixTrace terms)
  first NotAProblem $ do
    blocks <- traverse block blockEntries
    mkProblem variables constant (IntMap.fromList (zip [0 ..] objective)) (Vector.fromList blocks)
  where
    (substitution, terms) = trSubstitutionToIndexSubstitution scanValues info

    -- The first term is the identity, whose expectation value is 1.
    variables = Vector.fromList (map (Text.pack . show) (drop 1 terms))

    -- The name, the size and the entries of every block, the relaxation
    -- block last.
    blockEntries :: [(Text, Int, [MatrixEntry])]
    blockEntries =
      [ (Text.pack (OsString.toString (positiveMatrixTypeSlug blockType)), size, IntMap.findWithDefault [] b entriesOfBlock)
      | (b, blockType, size) <- zip3 [1 ..] info.blockTypes info.blockSizes ]
      <> [ ("relaxation", relaxation.size, Map.toList (FreeVect.vec <$> relaxation.entries))
         | Just relaxation <- [relaxationBlock terms] ]

    entriesOfBlock :: IntMap [MatrixEntry]
    entriesOfBlock = IntMap.fromListWith (<>)
      [ (b, [((row, column), substituteIndices substitution polynomial)])
      | chunk <- chunks, ((b, row, column), polynomial) <- chunk.entries ]

    matrixTrace = sum
      [ polynomial | (_, _, entries) <- blockEntries, ((row, column), polynomial) <- entries, row == column ]

    block :: (Text, Int, [MatrixEntry]) -> Either ProblemError Block
    block (name, size, entries) = mkBlock name labels constant matrices
      where
        labels = Vector.generate size (Text.pack . show . (+ 1))
        byTerm = matricesByTerm entries
        constant = IntMap.findWithDefault [] 0 byTerm
        matrices = IntMap.mapKeysMonotonic (subtract 1) (IntMap.delete 0 byTerm)

-- | A row and a column, counted from 1, and the entry there.
type MatrixEntry = ((Int, Int), FreeVect TermIndex Rational)

-- | A block's entries sorted by the term they multiply: the matrix of every
-- term. Rows and columns are counted from 1 in the polynomial SDP and from
-- 0 in the result.
matricesByTerm :: [MatrixEntry] -> IntMap [Entry]
matricesByTerm entries = IntMap.fromListWith (<>)
  [ (term, [MkEntry (row - 1) (column - 1) value])
  | ((row, column), polynomial) <- entries
  , (MkTermIndex term, value) <- FreeVect.toList polynomial ]
