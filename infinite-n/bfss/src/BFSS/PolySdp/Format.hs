{-# OPTIONS_GHC -fplugin=Hyperion.Static.Plugin #-}
{-# LANGUAGE DeriveAnyClass        #-}
{-# LANGUAGE DerivingStrategies    #-}
{-# LANGUAGE DuplicateRecordFields #-}
{-# LANGUAGE NoFieldSelectors      #-}
{-# LANGUAGE OverloadedRecordDot   #-}
{-# LANGUAGE OverloadedStrings     #-}
{-# LANGUAGE StaticPointers        #-}

-- | The files of a polynomial SDP. An SDP directory holds @info.bin@ (the
-- 'PolySdpInfo': the key, the blocks' sizes and types, and the
-- numbered list of terms), @info.json@ (the same, for people), and chunk
-- files, each a label and a run of entries @((block, row, column),
-- polynomial in term indices)@ in a binary stream. 'findPolySdpFiles' takes
-- every other @.bin@ file in the directory to be a chunk.
module BFSS.PolySdp.Format
  ( TermIndex (..)
  , listToIndexMap
  , PolySdpInfo (..)
  , PolySdpChunk (..)
  , PolySdpChunkEntry
  , chunkLabel
  , findPolySdpFiles
  , writePolySdpInfoJson
  , writePolySdpChunkBinaryTo
  , readPolySdpChunkBinary
  ) where

import BFSS.PolySdp                 (PolySdpKey, PositiveMatrixType)
import BFSS.Tr                      (MultiTr)
import BinaryStream                 qualified
import Bootstrap.Math.FreeVect      (FreeVect)
import Data.Aeson                   (FromJSON, ToJSON, ToJSONKey)
import Data.Binary                  (Binary)
import Data.List                    qualified as List
import Data.Map.Strict              (Map)
import Data.Map.Strict              qualified as Map
import Data.Store                   (Store)
import Data.Store.Instances         ()
import Data.String                  (fromString)
import GHC.Generics                 (Generic)
import Hyperion                     (Static (..))
import Hyperion.Log                 qualified as Log
import Hyperion.OsPath              (OsPath, takeExtension, (</>))
import Hyperion.OsString            (OsString)
import Hyperion.OsString            qualified as OsString
import Hyperion.Util.EncodeFile     (encodeJsonFileAtomic, writeFileAtomic)
import System.Directory.OsPath      (listDirectory)
import System.IO                    qualified as IO

newtype TermIndex = MkTermIndex Int
  deriving newtype (Eq, Ord, Num, Enum, Binary, Store, ToJSON, ToJSONKey, Static Binary)

instance Show TermIndex where
  show (MkTermIndex i) = "x_" <> show i

listToIndexMap :: Ord a => [a] -> Map a TermIndex
listToIndexMap xs = Map.fromList (zip xs [0 ..])

-- As a convention, we use TermIndex 0 for constant contributions. Right now, we
-- are relying on the Ord instance for MultiTr to put constants first.
data PolySdpInfo = MkPolySdpInfo
  { key        :: PolySdpKey
  , blockSizes :: [Int]
  , blockTypes :: [PositiveMatrixType]
  , terms      :: [MultiTr]
  } deriving (Eq, Ord, Show, Generic, Binary, Store, ToJSON, FromJSON)

data PolySdpChunk = MkPolySdpChunk
  { entries :: [PolySdpChunkEntry]
  , label   :: OsString
  } deriving (Eq, Ord, Show, Generic, Binary, Store)

-- | The block, the row and the column of an entry, each counted from 1, and
-- its value.
type PolySdpChunkEntry = ((Int, Int, Int), FreeVect TermIndex Rational)

-- | The label inside a chunk file, and hence the name of its @.dat-s@ piece:
-- @block_<b>_chunk_<c>@, both 1-based.
chunkLabel :: Int -> Int -> OsString
chunkLabel b c = fromString ("block_" <> show b <> "_chunk_" <> show c)

-- | The info file and the chunk files of an SDP directory.
findPolySdpFiles :: OsPath -> IO (OsPath, [OsPath])
findPolySdpFiles polySdpDir = do
  polySdpFiles <- filter ((== ".bin") . takeExtension) <$> listDirectory polySdpDir
  case List.partition (== "info.bin") polySdpFiles of
    ([infoFile], chunkFiles) -> pure ( polySdpDir </> infoFile
                                     , map (polySdpDir </>) chunkFiles
                                     )
    _                        -> ioError $ userError $
      "There is no info.bin of a polynomial SDP in " <> OsString.toString polySdpDir

-- | The JSON copy of the info, for people to read.
writePolySdpInfoJson :: OsPath -> PolySdpInfo -> IO ()
writePolySdpInfoJson = encodeJsonFileAtomic

-- | Write a chunk to the given path (the label inside is not consulted).
writePolySdpChunkBinaryTo :: OsPath -> PolySdpChunk -> IO ()
writePolySdpChunkBinaryTo path chunk = do
  Log.info "Writing PolySdpChunk" path
  -- An unfinished file under the final name would be read as a chunk with
  -- fewer entries.
  flip writeFileAtomic path $ \temporary ->
    IO.withBinaryFile temporary IO.WriteMode $ \h -> do
      BinaryStream.hPutRecord h chunk.label
      BinaryStream.hPutRecords h chunk.entries

readPolySdpChunkBinary :: OsPath -> IO PolySdpChunk
readPolySdpChunkBinary path = do
  Log.info "Reading PolySdpChunk" path
  IO.withBinaryFile (OsString.toString path) IO.ReadMode $ \h -> do
    label <- BinaryStream.hGetRecord h >>= maybe
      (fail "Missing PolySdpChunk label")
      pure
    entries <- BinaryStream.hGetRecords h
    pure $ MkPolySdpChunk entries label
