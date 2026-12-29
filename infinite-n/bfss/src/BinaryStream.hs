-- | Files that hold many records, written and read one at a time: each is its
-- length in 8 bytes, then the record.
module BinaryStream
  ( encodeRecord
  , hPutRecord
  , hPutRecords
  , hGetRecord
  , hGetRecords
  ) where

import Control.Monad           (when)
import Data.Binary.Get         (getWord64be, runGet)
import Data.ByteString.Builder qualified as Builder
import Data.ByteString         qualified as Strict
import Data.ByteString.Lazy    qualified as Lazy
import Data.Store              (Store)
import Data.Store              qualified as Store
import Data.Word               (Word64)
import Streaming.ByteString    qualified as ByteStream
import System.IO               (Handle)

encodeRecord :: Store a => a -> ByteStream.ByteStream IO ()
encodeRecord x =
  ByteStream.toStreamingByteString $
    Builder.word64BE (fromIntegral (Strict.length payload))
      <> Builder.byteString payload
  where
    payload = Store.encode x

hPutRecord :: Store a => Handle -> a -> IO ()
hPutRecord handle x = do
  _ <- ByteStream.hPut handle (encodeRecord x)
  pure ()

hPutRecords :: Store a => Handle -> [a] -> IO ()
hPutRecords handle = mapM_ (hPutRecord handle)

hGetRecord :: Store a => Handle -> IO (Maybe a)
hGetRecord handle = do
  lenBytes <- ByteStream.toLazy_ (ByteStream.hGetN 8 handle 8)
  if Lazy.null lenBytes
    then pure Nothing
    else do
      when (Lazy.length lenBytes /= 8) $
        fail "Unexpected EOF while reading record length"
      let len = runGet getWord64be lenBytes
      when (len > maxRecordLength) $
        fail "Record length does not fit in Int"
      payload <- ByteStream.toLazy_ (ByteStream.hGetN chunkSize handle (fromIntegral len))
      when (Lazy.length payload /= fromIntegral len) $
        fail "Unexpected EOF while reading record payload"
      case Store.decode (Lazy.toStrict payload) of
        Left err -> fail ("Failed to decode store record: " <> show err)
        Right x  -> pure (Just x)
  where
    chunkSize :: Int
    chunkSize = 32768

    maxRecordLength :: Word64
    maxRecordLength = fromIntegral (maxBound :: Int)

-- | Read all remaining records from a handle. This should be used with care:
-- unlike 'hGetRecord', it is not compatible with streaming because it retains
-- the complete result in memory.
hGetRecords :: Store a => Handle -> IO [a]
hGetRecords handle = go []
  where
    go acc = do
      record <- hGetRecord handle
      case record of
        Nothing -> pure (reverse acc)
        Just x  -> go (x : acc)
