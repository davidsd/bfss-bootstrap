module BinaryStreamSpec
  ( tests
  ) where

import BinaryStream     (hGetRecord, hGetRecords, hPutRecord, hPutRecords)
import Data.Store       (Store)
import System.Directory (removeFile)
import System.IO        (IOMode (ReadMode, WriteMode), hClose,
                         openBinaryTempFile, withBinaryFile)
import Test.Tasty       (TestTree, testGroup)
import Test.Tasty.HUnit (assertEqual, testCase)

withTempBinaryFile :: String -> (FilePath -> IO a) -> IO a
withTempBinaryFile template f = do
  (path, h) <- openBinaryTempFile "/tmp" template
  hClose h
  result <- f path
  removeFile path
  pure result

assertRoundTripRecord :: (Eq a, Show a, Store a) => a -> IO ()
assertRoundTripRecord x =
  withTempBinaryFile "binary-stream-record.bin" $ \path -> do
    withBinaryFile path WriteMode $ \h ->
      hPutRecord h x
    actual <- withBinaryFile path ReadMode $ \h ->
      hGetRecord h
    assertEqual "single record round-trips" (Just x) actual

tests :: TestTree
tests =
  testGroup
    "BinaryStream"
    [ testCase "single record round-trips" $
        assertRoundTripRecord ("alpha" :: String, [1 :: Int, 2, 3])
    , testCase "record stream round-trips in order" $
        withTempBinaryFile "binary-stream-records.bin" $ \path -> do
          let xs = [("alpha" :: String, [1 :: Int, 2]), ("beta", [3, 5, 8]), ("gamma", [])]
          withBinaryFile path WriteMode $ \h ->
            hPutRecords h xs
          actual <- withBinaryFile path ReadMode $ \h ->
            hGetRecords h
          assertEqual "record stream round-trips" xs actual
    , testCase "empty file yields no records" $
        withTempBinaryFile "binary-stream-empty.bin" $ \path -> do
          actualOne <- withBinaryFile path ReadMode $ \h ->
            hGetRecord h
          actualMany <- withBinaryFile path ReadMode $ \h ->
            hGetRecords h
          assertEqual "empty file yields Nothing" Nothing (actualOne :: Maybe Int)
          assertEqual "empty file yields empty stream" ([] :: [Int]) actualMany
    ]
