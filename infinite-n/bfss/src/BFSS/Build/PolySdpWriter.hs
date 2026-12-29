{-# OPTIONS_GHC -fplugin=Hyperion.Static.Plugin #-}
{-# LANGUAGE FlexibleInstances #-}
{-# LANGUAGE FlexibleContexts #-}
{-# LANGUAGE StandaloneDeriving #-}
{-# LANGUAGE ApplicativeDo         #-}
{-# LANGUAGE DataKinds             #-}
{-# LANGUAGE DeriveAnyClass        #-}
{-# LANGUAGE DerivingStrategies    #-}
{-# LANGUAGE DuplicateRecordFields #-}
{-# LANGUAGE NoFieldSelectors      #-}
{-# LANGUAGE OverloadedRecordDot   #-}
{-# LANGUAGE OverloadedStrings     #-}
{-# LANGUAGE ScopedTypeVariables   #-}
{-# LANGUAGE StaticPointers        #-}
{-# LANGUAGE TypeApplications      #-}
{-# LANGUAGE TypeFamilies          #-}
{-# LANGUAGE UndecidableInstances  #-}

-- | Writing the polynomial SDP block by block. The mathematics is in
-- "BFSS.PolySdp.Assembly"; this module only arranges it into tasks, each key
-- next to its task:
--
-- * /Finished block/ ('FinishedBlockKey'), one per block. Assembles the
--   block from its chunks (conjugating the singlet adjoint block by the
--   zero-vev matrix). Adds no tasks.
--
-- * /Block summary/ ('BlockSummaryKey'), one per block. Reads one finished
--   block and writes a small note: its size and the terms in it. Adds no
--   tasks.
--
-- * /SDP info/ ('PolySdpInfoKey' and 'PolySdpInfoJsonKey'), one per SDP.
--   Reads the notes, fixes the blocks' order, numbers the terms, and writes @info.bin@ and @info.json@. Adds no tasks.
--
-- * /Block chunks/ ('BlockChunksKey'), one per block. Reads one finished
--   block and the info, replaces terms by their numbers, and deals the entries into chunk files
--   ('PolySdpChunkKey') of 'chunkSize' entries each, a fixed number of files
--   per block with the trailing ones empty. The memory-heavy step, and it
--   holds one block. Adds no tasks.
--
-- * /PolySdp assembly/ ('PolySdpAssemblyKey'), one per SDP. Nothing to run:
--   it depends on the info files and on every chunk, so the SDP is finished
--   when it is. Adds no tasks.
--
-- The number of chunk files per block is a function of the block's size
-- bound, so every key is a static function of the keys before it. The chunk
-- files are the outputs of a task whose key is not a file ('BlockChunksKey'):
-- in the task chain a 'PolySdpChunkKey' stands for its producer's task, so
-- the assembly depends on every block's chunks task and no placeholder is
-- ever made. Nothing here knows which resolver a build uses.
module BFSS.Build.PolySdpWriter
  ( FinishedBlockKey (..)
  , BlockSummaryKey (..)
  , PolySdpInfoKey (..)
  , PolySdpInfoJsonKey (..)
  , BlockChunksKey (..)
  , PolySdpChunkKey (..)
  , chunkKeysOf
  , PolySdpAssemblyKey (..)
  , chunkCount
  ) where

import BFSS.Build.Config          (PolySdpBuildConfig (..), blockInfo,
                                   blockSizeBound, blockTypes, blocksDir)
import BFSS.Build.KeyPath         (declareOutputs, readInput, readInputs,
                                   saveToOutKey, saveToOutKeys)
import BFSS.Build.Estimates       (BuildTask (..))
import BFSS.Build.PositiveMatrices (ChunkedMatrixInfo (..),
                                    PositiveMatrixChunkKey)
import BFSS.Build.SingletVev      (SingletOpsZeroVevMatrixKey (..))
import BFSS.ToRelativePath        (ToRelativePath (..))
import BFSS.PolySdp               (CParity (..), PolySdpKey (..),
                                   PositiveMatrixType (..),
                                   positiveMatrixTypeSlug)
import BFSS.PolySdp.Assembly      (BlockSummary (..), OpMatrix, OpSparseMatrix,
                                   assembleBlock, blockEntries, blockPosition,
                                   conjugateSinglet, polySdpInfoOf,
                                   summarizeBlock)
import BFSS.PolySdp.Format        (PolySdpChunk (..), PolySdpInfo, chunkLabel,
                                   readPolySdpChunkBinary,
                                   writePolySdpChunkBinaryTo,
                                   writePolySdpInfoJson)
import Bootstrap.Build            (Fetches (..))
import Control.Monad              (unless)
import Data.Aeson                 (ToJSON)
import Data.Binary                (Binary)
import Data.List.Extra            (chunksOf)
import Data.Map.Strict            qualified as Map
import Data.String                (fromString)
import Data.Void                  (Void)
import GHC.Generics               (Generic)
import Hyperion                   (Process, Static (..))
import Hyperion.Util.ToPath      (hashBasePath)
import Hyperion.Log               qualified as Log
import Hyperion.OsPath            ((<.>), (</>))
import Hyperion.Scheduler         (ComputeValue (..), DepKeys, FetchesKey, FetchesPath,
                                   HasTaskChain (..), NumCPUs, TaskChain (..),
                                   TaskKey (..), TaskKind (..),
                                   ToFileStatKey (..), ReadValue (..), SaveValue (..), ValueType,
                                   contramapKey)
import Math.SparseSymmetricMatrix qualified as SparseSymmetric
import SparseRREF.SparseMatrix    qualified as SparseMatrix

---------- Finishing the blocks ----------

-- | One block of the SDP: assembled from its chunks, and conjugated by the
-- singlet zero-vev matrix if it is the singlet adjoint block. Rows that depend
-- on others stay in it: the exact reduction of a bound finds them
-- ("BFSS.Build.Reduction"). One per block.
data FinishedBlockKey = MkFinishedBlockKey
  { polySdpKey :: PolySdpKey
  , matType    :: PositiveMatrixType
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON, Static Binary, Static TaskKey, ReadValue, SaveValue, ToFileStatKey)

instance ToRelativePath FinishedBlockKey where
  toRelativePath key = blocksDir key.polySdpKey </> hashBasePath "finished_block" key <.> "bin"

type instance ValueType FinishedBlockKey = OpSparseMatrix

type instance DepKeys FinishedBlockKey = '[PositiveMatrixChunkKey, SingletOpsZeroVevMatrixKey]

-- | What is done to the assembled block before anything else: the C-even
-- sector of the singlet adjoint positivity block is conjugated by the
-- zero-vev matrix of that sector; every other block is left alone (the C-odd
-- sector's operators have zero expectation value already, since
-- @<C O> = <O>@).
singletConjugation
  :: (Applicative f, FetchesKey SingletOpsZeroVevMatrixKey f)
  => FinishedBlockKey -> f (OpMatrix -> OpMatrix)
singletConjugation key = case key.matType of
  AdjointPositivityMatrix 0 Even ->
    conjugateSinglet . SparseMatrix.toMatrix <$>
      fetch (MkSingletOpsZeroVevMatrixKey key.polySdpKey.level key.polySdpKey.scanOps :: SingletOpsZeroVevMatrixKey)
  _ -> pure id

instance ComputeValue FinishedBlockKey where
  computeValueM _ cfg key = do
    chunks <- traverse fetch info.chunkKeys
    conjugate <- singletConjugation key
    pure $ do
      let finished = SparseSymmetric.fromMatrix (conjugate (assembleBlock info.size chunks))
      Log.info "Finished block (matType, size)" (key.matType, finished.rows)
      pure finished
    where
      info = blockInfo cfg key.polySdpKey key.matType

-- | Assembles one block; adds no tasks.
instance TaskKey FinishedBlockKey where
  type TaskConfig FinishedBlockKey = PolySdpBuildConfig
  type StatKeyOf FinishedBlockKey = BuildTask
  toStatKey _ key = Just (FinishedBlock key.polySdpKey.level (blockSizeBound key.polySdpKey key.matType))
  tag _ = Just "FinishedBlock"

---------- Block summaries ----------

-- | A small note about one finished block: its size and its terms
-- ('BFSS.PolySdp.Assembly.BlockSummary'), which is all that the info of the
-- SDP needs, so that its task never holds a block. One per block.
data BlockSummaryKey = MkBlockSummaryKey
  { polySdpKey :: PolySdpKey
  , matType    :: PositiveMatrixType
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON, Static Binary, Static TaskKey, ReadValue, SaveValue, ToFileStatKey)

instance ToRelativePath BlockSummaryKey where
  toRelativePath key = blocksDir key.polySdpKey </> hashBasePath "block_summary" key <.> "bin"

type instance ValueType BlockSummaryKey = BlockSummary

type instance DepKeys BlockSummaryKey = '[FinishedBlockKey]

finishedBlockOfSummary :: BlockSummaryKey -> FinishedBlockKey
finishedBlockOfSummary key = MkFinishedBlockKey
  { polySdpKey = key.polySdpKey, matType = key.matType }

instance ComputeValue BlockSummaryKey where
  computeValue _ _ key =
    summarizeBlock <$> fetch (finishedBlockOfSummary key)

-- | Writes a small note about one finished block (its size and its terms);
-- adds no tasks.
instance TaskKey BlockSummaryKey where
  type TaskConfig BlockSummaryKey = PolySdpBuildConfig
  type StatKeyOf BlockSummaryKey = BuildTask
  toStatKey _ key = Just (BlockSummary key.polySdpKey.level (blockSizeBound key.polySdpKey key.matType))
  tag _ = Just "BlockSummary"

-- | Every block's summary, in the order of 'blockTypes'.
summaryKeysOf :: PolySdpKey -> [BlockSummaryKey]
summaryKeysOf polySdpKey =
  [ MkBlockSummaryKey { polySdpKey = polySdpKey, matType = matType }
  | matType <- blockTypes polySdpKey ]

---------- The info files ----------
--
-- The SDP directory, as 'BFSS.PolySdp.Format.findPolySdpFiles' reads it: @info.bin@, @info.json@
-- and the chunk files, which are every other @.bin@ file.

-- | The SDP's info: the blocks in order and the numbered terms. Its
-- file is the SDP directory's @info.bin@. One per SDP.
data PolySdpInfoKey = MkPolySdpInfoKey
  { polySdpKey :: PolySdpKey
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON, Static Binary, Static TaskKey, ReadValue, SaveValue, ToFileStatKey)

instance ToRelativePath PolySdpInfoKey where
  toRelativePath key = toRelativePath key.polySdpKey </> "info" <.> "bin"

type instance ValueType PolySdpInfoKey = PolySdpInfo

type instance DepKeys PolySdpInfoKey = '[BlockSummaryKey]

-- | From the block summaries held together.
polySdpInfoTask
  :: (Applicative f, FetchesPath PolySdpInfoKey f, FetchesPath BlockSummaryKey f)
  => NumCPUs -> PolySdpBuildConfig -> PolySdpInfoKey -> f (Process ())
polySdpInfoTask _ _ key = do
  getSummaries <- readInputs (summaryKeysOf key.polySdpKey)
  save <- saveToOutKey key
  pure $ save $ do
    summaries <- getSummaries
    pure $ polySdpInfoOf key.polySdpKey (Map.fromList (zip (blockTypes key.polySdpKey) summaries))

-- | Writes @info.bin@: the blocks in order and the numbered terms;
-- adds no tasks.
instance TaskKey PolySdpInfoKey where
  type TaskConfig PolySdpInfoKey = PolySdpBuildConfig
  type StatKeyOf PolySdpInfoKey = BuildTask
  taskKind = CustomTask polySdpInfoTask
  toStatKey _ key = Just (PolySdpInfoFile key.polySdpKey.level)
  tag _ = Just "PolySdpInfo"

infoKeyOf :: PolySdpKey -> PolySdpInfoKey
infoKeyOf polySdpKey = MkPolySdpInfoKey { polySdpKey = polySdpKey }

-- | The same info as JSON, @info.json@, for reading by people.
data PolySdpInfoJsonKey = MkPolySdpInfoJsonKey
  { polySdpKey :: PolySdpKey
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON, Static Binary, Static TaskKey, ToFileStatKey)

instance ToRelativePath PolySdpInfoJsonKey where
  toRelativePath key = toRelativePath key.polySdpKey </> "info" <.> "json"

type instance ValueType PolySdpInfoJsonKey = PolySdpInfo

instance SaveValue PolySdpInfoJsonKey where
  saveValue _ = writePolySdpInfoJson

type instance DepKeys PolySdpInfoJsonKey = '[PolySdpInfoKey]

instance ComputeValue PolySdpInfoJsonKey where
  computeValue _ _ key = fetch (infoKeyOf key.polySdpKey)

-- | Writes @info.json@, the same info for people to read; adds no tasks.
instance TaskKey PolySdpInfoJsonKey where
  type TaskConfig PolySdpInfoJsonKey = PolySdpBuildConfig
  type StatKeyOf PolySdpInfoJsonKey = BuildTask
  toStatKey _ key = Just (PolySdpInfoJson key.polySdpKey.level)
  tag _ = Just "PolySdpInfoJson"

---------- The chunks: one task per block, one output per chunk ----------

-- | The chunk files of one block of the SDP. This is the task; its outputs
-- are the 'PolySdpChunkKey's, a fixed number of files per block, and it has
-- no file of its own. One per block.
data BlockChunksKey = MkBlockChunksKey
  { polySdpKey :: PolySdpKey
  , matType    :: PositiveMatrixType
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON, Static Binary, Static TaskKey, ToFileStatKey)

-- | One chunk file of the SDP: up to @chunkSize@ entries of one block, in
-- the SDP directory. Written by 'BlockChunksKey', which it stands for in the
-- task chain. The SDP directory is the product: a
-- finished SDP is a finished build.
data PolySdpChunkKey = MkPolySdpChunkKey
  { polySdpKey :: PolySdpKey
  , matType    :: PositiveMatrixType
  , chunk      :: Int
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON, Static Binary, ToFileStatKey)

instance ToRelativePath PolySdpChunkKey where
  toRelativePath key =
    toRelativePath key.polySdpKey
    </> "block_" <> positiveMatrixTypeSlug key.matType <> "_chunk_" <> fromString (show key.chunk) <.> "bin"

type instance ValueType PolySdpChunkKey = PolySdpChunk

instance SaveValue PolySdpChunkKey where
  saveValue _ = writePolySdpChunkBinaryTo

instance ReadValue PolySdpChunkKey where
  readValue _ = readPolySdpChunkBinary

type instance DepKeys BlockChunksKey =
  '[FinishedBlockKey, PolySdpInfoKey]

-- | In the task chain a 'PolySdpChunkKey' is the 'BlockChunksKey' task that
-- writes it.
instance {-# OVERLAPPING #-} HasTaskChain m r c BlockChunksKey => HasTaskChain m r c PolySdpChunkKey where
  taskChain resolver cfg = case taskChain @m @r @c @BlockChunksKey resolver cfg of
    TaskNode link rest -> TaskNode (contramapKey blockChunksKeyOf link) rest

blockChunksKeyOf :: PolySdpChunkKey -> BlockChunksKey
blockChunksKeyOf key = MkBlockChunksKey
  { polySdpKey = key.polySdpKey, matType = key.matType }

-- | How many chunk files a block of the SDP gets: enough for every entry of
-- the upper triangle of the raw block, @chunkSize@ entries per file. A
-- function of the key alone; a finished block can be smaller and is sparser
-- than the raw one, so the trailing files are empty.
chunkCount :: PolySdpKey -> PositiveMatrixType -> Int
chunkCount key matType = max 1 ((n * (n + 1) `div` 2 + key.chunkSize - 1) `div` key.chunkSize)
  where
    n = blockSizeBound key matType

finishedBlockOfChunks :: BlockChunksKey -> FinishedBlockKey
finishedBlockOfChunks key = MkFinishedBlockKey
  { polySdpKey = key.polySdpKey, matType = key.matType }

chunkKeysOf :: PolySdpKey -> PositiveMatrixType -> [PolySdpChunkKey]
chunkKeysOf polySdpKey matType =
  [ MkPolySdpChunkKey { polySdpKey = polySdpKey, matType = matType, chunk = c }
  | c <- [1 .. chunkCount polySdpKey matType] ]

-- | Writes the chunk files, its outputs ('saveToOutKeys'), from the
-- finished block and the info, its inputs ('readInput'). Chunk
-- @c@ (1-based) holds entries @(c-1) * chunkSize@ to @c * chunkSize - 1@ of
-- the block; the trailing files hold a
-- label and no entries.
blockChunksTask
  :: ( Applicative f, FetchesPath PolySdpChunkKey f, FetchesPath FinishedBlockKey f
     , FetchesPath PolySdpInfoKey f )
  => NumCPUs -> PolySdpBuildConfig -> BlockChunksKey -> f (Process ())
blockChunksTask _ _ key = do
  getBlock <- readInput (finishedBlockOfChunks key)
  getInfo <- readInput (infoKeyOf key.polySdpKey)
  saveChunks <- saveToOutKeys chunkKeys
  pure $ saveChunks $ do
    block <- getBlock
    info <- getInfo
    let
      chunkSize = key.polySdpKey.chunkSize
      position = blockPosition info key.matType
      entries = blockEntries info position block
      -- Chunk c's entries, the trailing chunks empty.
      pieces = Map.fromList (zip [1 ..] (chunksOf chunkSize entries))
      pieceOf chunkKey = Map.findWithDefault [] chunkKey.chunk pieces
    Log.info "Block chunks (matType, position, entries, chunk files)"
      (key.matType, position, length entries, length chunkKeys)
    unless (length entries <= length chunkKeys * chunkSize) $
      Log.throwError "A block has more entries than its chunk files can hold; chunkCount underestimates the block"
    pure (\chunkKey -> MkPolySdpChunk { entries = pieceOf chunkKey, label = chunkLabel position chunkKey.chunk })
  where
    chunkKeys = chunkKeysOf key.polySdpKey key.matType

-- | Writes one block's chunk files, a fixed number of them; adds no tasks.
instance TaskKey BlockChunksKey where
  type TaskConfig BlockChunksKey = PolySdpBuildConfig
  type OutKey BlockChunksKey = PolySdpChunkKey
  type StatKeyOf BlockChunksKey = BuildTask
  taskKind = CustomTask blockChunksTask
  toStatKey _ key = Just (BlockChunks key.polySdpKey.level (blockSizeBound key.polySdpKey key.matType))
  tag _ = Just "BlockChunks"

---------- The assembly: the root, with nothing to run ----------

-- | The root of a build: nothing to run and no file of its own, it depends
-- on the info files and on every chunk of every block, so the SDP is
-- finished when it is.
data PolySdpAssemblyKey = MkPolySdpAssemblyKey
  { polySdpKey :: PolySdpKey
  } deriving (Eq, Ord, Show, Generic, Binary, ToJSON, Static Binary, Static TaskKey, ToFileStatKey)

type instance DepKeys PolySdpAssemblyKey = '[PolySdpInfoJsonKey, PolySdpChunkKey]

-- | Depends on the info files and on every chunk file of every block (that
-- is, on every block's chunks task), so the SDP directory is complete when
-- this task is; nothing to run and no file of its own. Adds no tasks.
instance TaskKey PolySdpAssemblyKey where
  type TaskConfig PolySdpAssemblyKey = PolySdpBuildConfig
  type OutKey PolySdpAssemblyKey = Void
  taskKind = NoOpTask $ \key ->
    declareOutputs [ chunkKey | matType <- blockTypes key.polySdpKey
                              , chunkKey <- chunkKeysOf key.polySdpKey matType ]
    *> declareOutputs [MkPolySdpInfoJsonKey { polySdpKey = key.polySdpKey }]
  tag _ = Just "PolySdpAssembly"

