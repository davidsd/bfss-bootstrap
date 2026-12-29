{-# OPTIONS_GHC -fplugin=Hyperion.Static.Plugin #-}
{-# LANGUAGE FlexibleInstances #-}
{-# LANGUAGE FlexibleContexts #-}
{-# LANGUAGE TypeApplications #-}
{-# LANGUAGE ScopedTypeVariables #-}
{-# LANGUAGE StandaloneDeriving #-}
{-# LANGUAGE ApplicativeDo         #-}
{-# LANGUAGE DataKinds             #-}
{-# LANGUAGE DeriveAnyClass        #-}
{-# LANGUAGE DerivingStrategies    #-}
{-# LANGUAGE DuplicateRecordFields #-}
{-# LANGUAGE LambdaCase            #-}
{-# LANGUAGE NoFieldSelectors      #-}
{-# LANGUAGE OverloadedRecordDot   #-}
{-# LANGUAGE OverloadedStrings     #-}
{-# LANGUAGE StaticPointers        #-}
{-# LANGUAGE TypeFamilies          #-}
{-# LANGUAGE UndecidableInstances  #-}


-- | The positive-matrix chunks: the tasks that compute the entries of the
-- positivity blocks, written in the free correlators.
--
-- A chunk is one block, a slice of its index pairs, and one shard of the
-- solutions ("BFSS.Shard"), or no shard.
-- The entry of a pair is a sum over pairs of terms of the two sector
-- vectors, each term's inner product a joined trace times closed traces of
-- lower level; the shard of a term is that of its joined trace's orbit,
-- known from the letters alone ("BFSS.PositivityBlocks", which holds the
-- mathematics of the entries), and 'Nothing' when the joined trace is at a
-- level read whole. A chunk
-- rewrites, for its pairs, only the terms of its shard, reading that
-- shard's file of each solution plus the lower levels whole
-- ('BFSS.Shard.shardedLevels'); its file holds the part of each entry that its
-- shard contributes, and the block's assembly adds the parts up
-- ('BFSS.PolySdp.Assembly.assembleBlock'). The chunks of a block are formed
-- shard by shard, so that a task reads one shard pair: for each shard the
-- block touches, the pairs whose terms include it, sliced.
--
-- For the adjoint positivity blocks every entry's supersymmetry variations
-- spread over many shards, so a pair appears in many chunks and each chunk
-- recomputes its pairs' variations.
module BFSS.Build.PositiveMatrices
  ( PositiveMatrixChunkKey (..)
  , PositiveMatricesKey (..)
  , ChunkedMatrixInfo(..)
  , SparseMatrixEntries
  , chunkEntries
  , positiveMatrixChunkKeyMap
  , positiveMatrixBlockSize
  , positiveMatrixBlockSizes
  ) where

import BFSS.Build.DynamicalSolution (DynamicalShardKey, dynamicalShardKeyOf,
                                     lowerLevelDynamicalKeys, readDynamicalShards)
import BFSS.Build.Estimates         (BuildTask (..))
import BFSS.Build.KeyPath           (keyPaths, saveToOutKey)
import BFSS.Build.KinematicSolution (KinematicShardKey (..),
                                     kinematicShardKeyOf,
                                     lowerLevelKinematicKeys,
                                     readKinematicShards)
import BFSS.ToRelativePath          (ToRelativePath (..))
import BFSS.ChargeConjugation       (adjointSectorBases, positivitySectorBases)
import BFSS.DynamicalSolution       (DynamicalSolution)
import BFSS.KinematicSolution       (KinematicSolution)
import BFSS.Level                   (Level, levelSlug)
import BFSS.PolySdp                 (PolySdpType (..), PositiveMatrixType (..))
import BFSS.PositivityBlocks        (blockBasis, blockEntry, blockShardTable, fermionBoundBases,
                                     entryShards)
import BFSS.Shard                   (Shard)
import BFSS.Tr                      (Tr, TracePolynomial)
import Control.Monad.IO.Class       (liftIO)
import Data.Aeson                   (ToJSON)
import Data.Binary                  (Binary)
import Data.Map.Lazy                qualified as LazyMap
import Data.MemoTrie                (memo)
import Data.List.Extra              (chunksOf)
import Data.Maybe                   (maybeToList)
import Data.Map.Strict              (Map)
import Data.Map.Strict              qualified as Map
import Data.Set                     qualified as Set
import GHC.Generics                 (Generic)
import Hyperion                     (Process, Static (..))
import Hyperion.Util.ToPath        (dirScatteredHashBasePath)
import Hyperion.Log                 qualified as Log
import Hyperion.OsPath              ((<.>), (</>))
import Hyperion.Scheduler           (DepKeys, FetchesPath, NumCPUs,
                                     TaskKey (..),
                                     TaskKind (..), ToFileStatKey (..),
                                     ReadValue (..), SaveValue (..),
                                     ValueType)
import Math.Bn.Weight               (Weight)

---------- Keys and Values ----------

-- | One chunk: the terms of the given index pairs of one block whose joined
-- trace lies in 'topShard' ('Nothing': at a level read whole), rewritten in
-- the free correlators.
data PositiveMatrixChunkKey = MkPositiveMatrixChunkKey
  { level      :: Level
  , indexPairs :: [(Int, Int)]
  , scanOps    :: [Tr]
  , posMatType :: PositiveMatrixType
  , topShard   :: Maybe Shard
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON, Static Binary, Static TaskKey, ReadValue, SaveValue, ToFileStatKey)

type SparseMatrixEntries a = Map (Int, Int) a

type instance ValueType PositiveMatrixChunkKey = SparseMatrixEntries TracePolynomial

-- | The positive matrices of an SDP: which blocks it has (the level and the
-- SDP type decide that) and into about how many chunks they are cut.
data PositiveMatricesKey = MkPositiveMatricesKey
  { level              :: Level
  , scanOps            :: [Tr]
  , polySdpType        :: PolySdpType
  , approxNumChunks    :: Int
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON)

---------- Basic computation ----------

type instance DepKeys PositiveMatrixChunkKey = '[DynamicalShardKey, KinematicShardKey]

-- | The chunk's entries: for each of its pairs, the part of the entry that
-- the chunk's shard contributes, rewritten with the given solutions (the
-- shard's and the lower levels'). Pure, so that the test "PositiveMatricesSpec"
-- can add the chunks of a block up and compare with the whole entries.
chunkEntries :: KinematicSolution -> DynamicalSolution -> PositiveMatrixChunkKey -> SparseMatrixEntries TracePolynomial
chunkEntries kinematic dynamical key =
  Map.fromList [ (pair, blockEntry kinematic dynamical key.level basis key.topShard pair) | pair <- key.indexPairs ]
  where
    basis = blockBasis key.level key.posMatType

-- | Writes the chunk file ('saveToOutKey') from its inputs ('keyPaths'):
-- the process reads the lower levels and the chunk's shard of both
-- solutions, computes the entries, and writes them.
positiveMatrixChunkTask
  :: ( Applicative f, FetchesPath PositiveMatrixChunkKey f, FetchesPath KinematicShardKey f
     , FetchesPath DynamicalShardKey f )
  => NumCPUs -> () -> PositiveMatrixChunkKey -> f (Process ())
positiveMatrixChunkTask _ _ key = do
  kinematicFiles <- keyPaths (lowerLevelKinematicKeys key.level <> topShardKinematicKey)
  dynamicalFiles <- keyPaths (lowerLevelDynamicalKeys key.level key.scanOps <> topShardDynamicalKey)
  saveChunk <- saveToOutKey key
  pure $ saveChunk $ do
    kinematic <- liftIO $ readKinematicShards kinematicFiles
    dynamical <- liftIO $ readDynamicalShards dynamicalFiles
    let entries = chunkEntries kinematic dynamical key
    Log.info "Positive-matrix chunk (block, shard, pairs, shard files read)"
      (key.posMatType, key.topShard, length key.indexPairs, length kinematicFiles + length dynamicalFiles)
    pure entries
  where
    -- The chunk's shard's file of each solution: none for a chunk of the
    -- levels read whole, and no dynamical one for a level without a solve.
    topShardKinematicKey = [ kinematicShardKeyOf shard | Just shard <- [key.topShard] ]
    topShardDynamicalKey = maybeToList (key.topShard >>= dynamicalShardKeyOf key.scanOps)

-- | Computes the part of its pairs' entries that its shard contributes;
-- adds no tasks.
instance TaskKey PositiveMatrixChunkKey where
  type StatKeyOf PositiveMatrixChunkKey = BuildTask
  taskKind = CustomTask positiveMatrixChunkTask
  toStatKey _ key = Just (PositiveMatrixChunk key.level)
  tag _ = Just "PositiveMatrixChunk"

instance ToRelativePath PositiveMatrixChunkKey where
  toRelativePath key =
    "positive_matrix_chunks"
    </> levelSlug key.level
    </> dirScatteredHashBasePath "positive_matrix_chunk" key
    <.> "bin"

data ChunkedMatrixInfo = MkChunkedMatrixInfo
  { size      :: Int
  , chunkKeys :: [PositiveMatrixChunkKey]
  }

-- | The dimension of a raw block: the size of the sector's basis, for an
-- inner-product block and for an adjoint positivity block alike. A function
-- of the level and the block alone.
positiveMatrixBlockSize :: Level -> PositiveMatrixType -> Int
positiveMatrixBlockSize level = \case
  InnerProductMatrix weight parity      -> length (positivitySectorBases level Map.! weight Map.! parity)
  AdjointPositivityMatrix weight parity -> length (adjointSectorBases level Map.! weight Map.! parity)
  FermionBoundMatrix weight             -> length (fermionBoundBases level Map.! weight)

-- | The inner-product blocks of a level: the C-even and C-odd sectors of
-- every weight, leaving out a sector with no operators.
innerProductBlockTypes :: Level -> [PositiveMatrixType]
innerProductBlockTypes level =
  [ InnerProductMatrix weight parity
  | (weight, sectors) <- Map.toList (positivitySectorBases level)
  , (parity, basis) <- Map.toList sectors
  , not (null basis) ]

-- | The adjoint positivity blocks of an adjoint gap bound at the weight: the
-- C-even and C-odd sectors, leaving out a sector with no operators.
adjointBlockTypes :: Level -> Weight 4 -> [PositiveMatrixType]
adjointBlockTypes level lambda =
  [ AdjointPositivityMatrix lambda parity
  | (parity, basis) <- Map.toList (adjointSectorBases level Map.! lambda)
  , not (null basis) ]

-- | The fermion-bound localizing blocks of a level, one per weight with
-- operators ('BFSS.PositivityBlocks.fermionBoundBases').
fermionBoundBlockTypes :: Level -> [PositiveMatrixType]
fermionBoundBlockTypes level = map FermionBoundMatrix (Map.keys (fermionBoundBases level))

-- | The blocks of a polynomial SDP: the inner-product blocks of the level,
-- for an adjoint gap bound the adjoint positivity blocks of that weight, and
-- with the fermion bound its localizing blocks.
polySdpBlockTypes :: Level -> PolySdpType -> [PositiveMatrixType]
polySdpBlockTypes level polySdpType = innerProductBlockTypes level <> case polySdpType of
  NormPositivity             -> []
  AdjointGapBound lambda     -> adjointBlockTypes level lambda
  NormPositivityFermionBound -> fermionBoundBlockTypes level

-- | The blocks of a polynomial SDP and their sizes, without needing a chunk
-- count.
positiveMatrixBlockSizes :: Level -> PolySdpType -> Map PositiveMatrixType Int
positiveMatrixBlockSizes level polySdpType =
  Map.fromList [ (matType, positiveMatrixBlockSize level matType) | matType <- polySdpBlockTypes level polySdpType ]

positiveMatrixChunkKeyMap :: PositiveMatricesKey -> Map PositiveMatrixType ChunkedMatrixInfo
positiveMatrixChunkKeyMap key =
  Map.fromList
    [ (posMatType, chunkedInfo (entriesPerChunkIn posMatType) posMatType)
    | posMatType <- polySdpBlockTypes key.level key.polySdpType ]
  where
    -- Right now we compute chunkSize only from the inner-product blocks. TODO: we
    -- could also try to include the adjoint positivity matrix if it exists.
    matrixSizes = map (positiveMatrixBlockSize key.level) (innerProductBlockTypes key.level)
    numElts = sum [(n * (n + 1)) `div` 2 | n <- matrixSizes]
    chunkSize = ceiling (toRational numElts / toRational key.approxNumChunks)

    entriesPerChunkIn = \case
      -- At level 11, there seems to be a huge slowdown in computing adjoint
      -- positivity matrices, so we make the chunk size extra small
      AdjointPositivityMatrix _ _ | key.level == 11 -> 3
      _                                             -> chunkSize

    -- One block's chunks, shard by shard: for each shard the block's
    -- entries touch (and the no-shard part), the pairs whose terms include
    -- it, so many per file. A pair whose terms lie in several shards is in one
    -- chunk per shard, each holding its shard's part of the entry.
    chunkedInfo entriesPerChunk posMatType = MkChunkedMatrixInfo
      { size = positiveMatrixBlockSize key.level posMatType
      , chunkKeys = do
          (shard, pairs) <- Map.toList pairsByShard
          indexPairs <- chunksOf entriesPerChunk pairs
          pure MkPositiveMatrixChunkKey
            { level = key.level
            , indexPairs = indexPairs
            , scanOps = key.scanOps
            , posMatType = posMatType
            , topShard = shard
            }
      }
      where
        pairsByShard = blockPairsByShard key.level posMatType

-- | A block's pairs (i <= j) by the shards their terms touch: a function
-- of the level and the block alone, and the dear part of
-- 'positiveMatrixChunkKeyMap'. With the shards of the block's strings
-- tabulated once ('BFSS.PositivityBlocks.blockShardTable'), all of level 13
-- takes 2.5 s, against hours for joining every pair of the two vectors'
-- operators. The scheduler finds a task's files by running its declaration
-- several times while it builds the task map (whether the outputs exist, the
-- dependencies, the inputs), and a task that names a block's chunks asks for
-- this each time. So it is memoized on the level, as
-- 'BFSS.ChargeConjugation.positivitySectorBases' is: a map of the level's
-- blocks whose values are worked out the first time a block is asked for and
-- kept for the life of the process.
blockPairsByShard :: Level -> PositiveMatrixType -> Map (Maybe Shard) [(Int, Int)]
blockPairsByShard level matType = case matType of
  InnerProductMatrix _ _      -> innerProductPairsByShard level Map.! matType
  AdjointPositivityMatrix _ _ -> adjointPairsByShard level Map.! matType
  FermionBoundMatrix _        -> fermionBoundPairsByShard level Map.! matType

-- | 'blockPairsByShard' for every block of a level, one table for each kind,
-- so that a norm-positivity build never works out the adjoint sectors.
innerProductPairsByShard, adjointPairsByShard, fermionBoundPairsByShard
  :: Level -> Map PositiveMatrixType (Map (Maybe Shard) [(Int, Int)])
innerProductPairsByShard = memo (pairsByShardIn innerProductBlockTypes)
adjointPairsByShard      = memo (pairsByShardIn allAdjointBlockTypes)
  where
    allAdjointBlockTypes level = concatMap (adjointBlockTypes level) (Map.keys (adjointSectorBases level))
fermionBoundPairsByShard = memo (pairsByShardIn fermionBoundBlockTypes)

pairsByShardIn :: (Level -> [PositiveMatrixType]) -> Level -> Map PositiveMatrixType (Map (Maybe Shard) [(Int, Int)])
pairsByShardIn blockTypes level =
  LazyMap.fromList [ (matType, pairsByShardOf level matType) | matType <- blockTypes level ]

-- Each shard's pairs in order: gathered last first and then reversed, for
-- appending each pair to the end of the list makes reading the list cost
-- the square of its length (a level-13 block has 223,000 pairs).
pairsByShardOf :: Level -> PositiveMatrixType -> Map (Maybe Shard) [(Int, Int)]
pairsByShardOf level matType = Map.map reverse $ Map.fromListWith (<>)
  [ (shard, [(i, j)])
  | i <- [1 .. n], j <- [1 .. n], i <= j
  , shard <- Set.toList (entryShards table (i, j)) ]
  where
    n = positiveMatrixBlockSize level matType
    table = blockShardTable level (blockBasis level matType)

