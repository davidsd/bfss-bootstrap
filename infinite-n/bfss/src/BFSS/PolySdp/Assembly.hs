{-# LANGUAGE DeriveAnyClass        #-}
{-# LANGUAGE DerivingStrategies    #-}
{-# LANGUAGE DuplicateRecordFields #-}
{-# LANGUAGE NoFieldSelectors      #-}
{-# LANGUAGE OverloadedRecordDot   #-}
{-# LANGUAGE OverloadedStrings     #-}

-- | Assembling a polynomial SDP from its finished blocks, as pure functions.
-- The build does it block by block, so that only one block is ever in
-- memory:
--
-- 1. 'assembleBlock' adds up the chunks of a block, and 'conjugateSinglet'
--    conjugates the singlet adjoint positivity block by the matrix of
--    zero-vev relations.
-- 2. 'summarizeBlock', one block at a time: a small note of its size and its
--    terms.
-- 3. 'polySdpInfoOf', from the notes alone: the info file.
-- 4. 'blockEntries', one block at a time: the entries as the chunks carry
--    them. "BFSS.Build.PolySdpWriter" deals them into chunk files.
--
-- Every block and every term stays, also those that depend on others: the
-- exact reduction of a bound finds them ("BFSS.Build.Reduction"). Nothing here
-- knows about tasks; the file writing is "BFSS.PolySdp.Format".
module BFSS.PolySdp.Assembly
  ( OpMatrix
  , OpSparseMatrix
  , assembleBlock
  , conjugateSinglet
  , BlockSummary (..)
  , summarizeBlock
  , polySdpInfoOf
  , blockPosition
  , blockEntries
  ) where

import BFSS.PolySdp             (PolySdpKey (..), PositiveMatrixType)
import BFSS.PolySdp.Format      (PolySdpChunkEntry, PolySdpInfo (..),
                                 listToIndexMap)
import BFSS.Tr                  (MultiTr, TracePolynomial)
import Bootstrap.Math.FreeVect  qualified as FreeVect
import Bootstrap.Math.MonoidRing (MonoidRing (..))
import Data.List                qualified as List
import Data.Map.Strict          (Map)
import Data.Map.Strict          qualified as Map
import Data.Matrix              (Matrix)
import Data.Matrix              qualified as Matrix
import Data.Set                 (Set)
import Data.Set                 qualified as Set
import Data.Store               (Store)
import GHC.Generics             (Generic)
import Math.SparseSymmetricMatrix (SparseSymmetricMatrix (..))
import Math.SparseSymmetricMatrix qualified as SparseSymmetric

type OpMatrix = Matrix TracePolynomial

type OpSparseMatrix = SparseSymmetricMatrix TracePolynomial

-- | A block of the given dimension from the sparse entries of its chunks
-- (upper triangle, 1-based). An entry may be spread over several
-- chunks, one per shard of the solutions ("BFSS.Build.PositiveMatrices"),
-- each holding the part of the entry that shard's traces contribute; the
-- parts add up.
assembleBlock :: Int -> [Map (Int, Int) TracePolynomial] -> OpMatrix
assembleBlock size chunks =
  SparseSymmetric.toMatrix (MkSparseSymmetricMatrix size size (Map.unionsWith (+) chunks))

-- | The C-even sector of the singlet adjoint positivity block, conjugated
-- by the matrix of zero-vev relations among its operators: @n M n^T@.
-- Every 'AdjointPositivityMatrix 0 Even' block needs this before anything
-- else is done to it; the C-odd sector has zero expectation values already.
conjugateSinglet :: OpMatrix -> OpMatrix -> OpMatrix
conjugateSinglet n m = n * m * Matrix.transpose n

-- | What the info of the SDP needs to know about one finished block.
data BlockSummary = MkBlockSummary
  { size  :: Int
  , terms :: Set MultiTr
  } deriving (Eq, Show, Generic, Store)

summarizeBlock :: OpSparseMatrix -> BlockSummary
summarizeBlock mat = MkBlockSummary
  { size  = mat.rows
  , terms = foldMap (Map.keysSet . FreeVect.toMap . getMonoidRing) mat.elements
  }

-- | The info of the SDP: the blocks in order, and the numbered terms.
polySdpInfoOf :: PolySdpKey -> Map PositiveMatrixType BlockSummary -> PolySdpInfo
polySdpInfoOf key summaries = MkPolySdpInfo
  { key        = key
  , blockSizes = map (.size) (Map.elems summaries)
  , blockTypes = Map.keys summaries
  , terms      = Set.toList (foldMap (.terms) summaries)
  }

-- | The 1-based position of a block among the blocks of the SDP, which the
-- entries and the chunk labels carry.
blockPosition :: PolySdpInfo -> PositiveMatrixType -> Int
blockPosition info matType = case List.elemIndex matType info.blockTypes of
  Just i  -> i + 1
  Nothing -> error ("The SDP has no block " <> show matType)

-- | The entries of one block as the chunks carry them: terms replaced by
-- their numbers, in the block's own order, tagged with the block's position.
blockEntries :: PolySdpInfo -> Int -> OpSparseMatrix -> [PolySdpChunkEntry]
blockEntries info b mat =
  [ ((b, i, j), substIndices x) | ((i, j), x) <- Map.toList mat.elements ]
  where
    termIndex = listToIndexMap info.terms
    substIndices = FreeVect.mapBasis (termIndex Map.!) . getMonoidRing
