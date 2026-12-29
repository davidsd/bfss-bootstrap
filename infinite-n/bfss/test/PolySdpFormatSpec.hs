{-# LANGUAGE OverloadedRecordDot #-}
{-# LANGUAGE OverloadedStrings   #-}

module PolySdpFormatSpec
  ( tests
  ) where

import BFSS.PolySdp.Format       (PolySdpChunk (..), readPolySdpChunkBinary,
                                  writePolySdpChunkBinaryTo)
import Bootstrap.Math.FreeVect   (vec)
import Control.Exception         (ErrorCall, evaluate, try)
import Hyperion.OsPath           (OsPath, (</>))
import Hyperion.OsString         (fromString)
import System.Directory.OsPath   (listDirectory)
import System.IO.Temp            (withSystemTempDirectory)
import Test.Tasty                (TestTree, testGroup)
import Test.Tasty.HUnit          (assertEqual, testCase)

chunk :: PolySdpChunk
chunk = MkPolySdpChunk
  { entries = [ ((1, 1, j), vec (fromIntegral j)) | j <- [1 .. 3] ]
  , label   = "block_1_chunk_1"
  }

withFolder :: (OsPath -> IO a) -> IO a
withFolder f = withSystemTempDirectory "poly-sdp-format" (f . fromString)

tests :: TestTree
tests =
  testGroup
    "PolySdp.Format"
    [ testCase "a chunk is read as it was written" $
        withFolder $ \folder -> do
          let path = folder </> "chunk.bin"
          writePolySdpChunkBinaryTo path chunk
          readPolySdpChunkBinary path >>= assertEqual "the chunk" chunk
    , testCase "a chunk whose writing fails leaves no file" $
        withFolder $ \folder -> do
          let broken = chunk { entries = chunk.entries <> [error "an entry that fails"] }
          result <- try (writePolySdpChunkBinaryTo (folder </> "chunk.bin") broken >>= evaluate)
          assertEqual "the writing fails" True (either (\e -> const True (e :: ErrorCall)) (const False) result)
          listDirectory folder >>= assertEqual "the files that are left" []
    ]
