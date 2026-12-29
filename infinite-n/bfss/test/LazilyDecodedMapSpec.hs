{-# LANGUAGE ScopedTypeVariables #-}

-- | Storing a map value by value: the round trip, the stored form, the
-- entry-by-entry writer, and that a value is decoded only when it is used.
module LazilyDecodedMapSpec (tests) where

import Control.Exception (ErrorCall, evaluate, try)
import Data.ByteString   qualified as BS
import Data.Either       (isLeft)
import Data.Map.Strict   (Map)
import Data.Map.Strict   qualified as Map
import Data.Store        (Size (..), Store (..), decodeEx, encode)
import LazilyDecodedMap  (LazilyDecodedMap (..), hPutLazilyDecodedMap)
import System.Directory  (removeFile)
import System.IO         (IOMode (WriteMode), withBinaryFile)
import Test.Tasty        (TestTree, testGroup)
import Test.Tasty.HUnit  (assertBool, assertEqual, testCase)

sample :: Map String [Rational]
sample = Map.fromList [ ("a", [1, 1/2]), ("bb", []), ("c", [3, 4, -5/7]) ]

-- | An integer whose stored form is a plain 'Int' but which cannot be
-- decoded: decoding it is the error.
newtype Undecodable = MkUndecodable Int

instance Store Undecodable where
  size = ConstSize 8
  poke (MkUndecodable n) = poke n
  peek = error "a value was decoded"

tests :: TestTree
tests = testGroup "LazilyDecodedMap"
  [ testCase "a map comes back from its stored form" $
      assertEqual "" sample (toMap (decodeEx (encode (MkLazilyDecodedMap sample))))
  , testCase "the stored form is that of the map with every value encoded" $
      assertEqual "" (encode (Map.map encode sample)) (encode (MkLazilyDecodedMap sample))
  , testCase "the size is the length of the stored form" $
      assertEqual "" (BS.length (encode (MkLazilyDecodedMap sample))) (case size of VarSize f -> f (MkLazilyDecodedMap sample); ConstSize n -> n)
  , testCase "the map written entry by entry is the stored form of the whole map" $ do
      let path = "lazily-decoded-map-test.bin"
      withBinaryFile path WriteMode $ \handle ->
        hPutLazilyDecodedMap handle [ (key, pure value) | (key, value) <- Map.toAscList sample ]
      written <- BS.readFile path
      removeFile path
      assertEqual "" (encode (MkLazilyDecodedMap sample)) written
  , testCase "reading a map decodes no value; using one decodes it" $ do
      let stored = encode (MkLazilyDecodedMap (Map.fromList [ (k, MkUndecodable k) | k <- [1 .. 5 :: Int] ]))
          readBack = toMap (decodeEx stored :: LazilyDecodedMap Int Undecodable)
      assertEqual "keys" [1 .. 5] (Map.keys readBack)
      used <- try (evaluate (case Map.lookup 3 readBack of Just (MkUndecodable n) -> n; Nothing -> 0))
      assertBool "the value was decoded when used" (isLeft (used :: Either ErrorCall Int))
  ]
