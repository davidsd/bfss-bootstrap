{-# LANGUAGE ScopedTypeVariables #-}

-- | A map stored value by value, so that whoever reads it back decodes a
-- value only when it is first used.
--
-- The kinematic and dynamical solutions of the large levels are maps from
-- pivots to long combinations of correlators. Decoded whole, such a
-- map takes three to five times the memory of its file, while a task that rewrites correlators looks
-- up a small part of it. A map stored this way is read back as its keys,
-- decoded, over the undecoded bytes of the values; each value is decoded
-- the first time it is used and stays decoded. So a task holding such a
-- map pays the bytes of the file plus the values it touches.
--
-- The stored form is exactly that of a @Map k ByteString@ whose values are
-- the encodings of the values (a test checks this): the store package's
-- marker for a map written in key order, the number of entries, then for
-- each entry in key order the key, the byte length of the value and the
-- value's own encoding. So a tool can read such a file as a plain map of
-- byte strings, and a file written as one reads back as this. Reading
-- copies each value's bytes out of the file into a 'ByteString' of its
-- own; a value that does not decode throws where it is used, not when the
-- file is read. Writing a whole map needs its values in memory;
-- 'hPutLazilyDecodedMap' writes the same form entry by entry for a map
-- too large for that.
module LazilyDecodedMap
  ( LazilyDecodedMap (..)
  , hPutLazilyDecodedMap
  ) where

import Control.Monad       (forM_, replicateM)
import Data.ByteString     (ByteString)
import Data.ByteString     qualified as BS
import Data.Map.Lazy       qualified as Map.Lazy
import Data.Map.Strict     (Map)
import Data.Map.Strict     qualified as Map
import Data.Store          (Size (..), Store (..), decodeEx, encode)
import Data.Store.Internal (getSize)
import Data.Word           (Word32)
import System.IO           (Handle)

newtype LazilyDecodedMap k v = MkLazilyDecodedMap { toMap :: Map k v }

-- | The word the store package writes before a map whose entries it wrote
-- in key order (its unexported @markMapPokedInAscendingOrder@); on reading
-- such a map it skips the sorting. Written and checked here so that the
-- stored form is a stored map. Taken from the package itself rather than
-- copied as a number: the encoding of an empty map is this word followed
-- by a zero count, whatever the installed version.
mapInKeyOrder :: Word32
mapInKeyOrder = decodeEx (BS.take 4 (encode (Map.empty :: Map Int ())))

instance (Ord k, Store k, Store v) => Store (LazilyDecodedMap k v) where
  size = VarSize $ \(MkLazilyDecodedMap m) ->
    getSize mapInKeyOrder + getSize (Map.size m)
    + sum [ getSize k + getSize (0 :: Int) + getSize v | (k, v) <- Map.toList m ]

  poke (MkLazilyDecodedMap m) = do
    poke mapInKeyOrder
    poke (Map.size m)
    mapM_ pokeEntry (Map.toAscList m)
    where
      -- The value's length before the value: the layout of a stored
      -- 'ByteString', so that the reader can take the value's bytes as one.
      pokeEntry (k, v) = do
        poke k
        poke (getSize v)
        poke v

  peek = do
    marker :: Word32 <- peek
    n <- peek
    entries <- replicateM n peekEntry
    let build = if marker == mapInKeyOrder then Map.Lazy.fromDistinctAscList else Map.Lazy.fromList
    pure (MkLazilyDecodedMap (build entries))
    where
      -- The value stays a 'ByteString' until it is used.
      peekEntry = do
        k <- peek
        bytes :: ByteString <- peek
        pure (k, decodeEx bytes)

-- | Writes the stored form of a map entry by entry, for a map too large to
-- hold: the entries must come in ascending key order, and each value is
-- produced when its turn comes and dropped once written. What is written
-- is byte for byte what 'encode' of the whole map gives (a test checks
-- it), so it reads back as a 'LazilyDecodedMap'.
hPutLazilyDecodedMap :: (Store k, Store v) => Handle -> [(k, IO v)] -> IO ()
hPutLazilyDecodedMap handle entries = do
  BS.hPut handle (encode mapInKeyOrder)
  BS.hPut handle (encode (length entries))
  forM_ entries $ \(key, produceValue) -> do
    value <- produceValue
    let bytes = encode value
    BS.hPut handle (encode key)
    BS.hPut handle (encode (BS.length bytes))
    BS.hPut handle bytes
