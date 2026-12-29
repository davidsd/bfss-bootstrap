-- | A memo table for a function whose argument has a compact integer code:
-- the results are kept in a map from the code to the value, which grows as
-- the function is called. Used for the SO(9) recoupling coefficients of
-- "BFSS.Chain", which are looked up millions of times per operator; the
-- generic tries of "Data.MemoTrie" walk the key's digits one by one, which
-- is much slower.
--
-- The table is a global variable, the standard Haskell idiom for one: a
-- top-level 'MemoTable' made with 'unsafePerformIO' and marked NOINLINE so
-- that there is exactly one. Looking a value up or adding one is invisible
-- from outside, since the function memoized is pure; two threads asking for
-- the same missing key both compute it, which is harmless.
module BFSS.Memo
  ( MemoTable
  , newMemoTable
  , memoWith
  ) where

import Data.IntMap        (IntMap)
import Data.IntMap        qualified as IntMap
import Data.IORef         (IORef, atomicModifyIORef', newIORef, readIORef)
import System.IO.Unsafe   (unsafePerformIO)

newtype MemoTable v = MkMemoTable (IORef (IntMap v))

newMemoTable :: IO (MemoTable v)
newMemoTable = MkMemoTable <$> newIORef IntMap.empty

-- | The value stored under the key, or the given value, stored first.
memoWith :: MemoTable v -> Int -> v -> v
memoWith (MkMemoTable ref) key value = unsafePerformIO $ do
  table <- readIORef ref
  case IntMap.lookup key table of
    Just stored -> pure stored
    Nothing -> do
      atomicModifyIORef' ref (\t -> (IntMap.insert key value t, ()))
      pure value
{-# NOINLINE memoWith #-}
