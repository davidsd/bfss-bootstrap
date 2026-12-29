{-# LANGUAGE ApplicativeDo         #-}
{-# LANGUAGE DuplicateRecordFields #-}
{-# LANGUAGE NoFieldSelectors      #-}
{-# LANGUAGE OverloadedRecordDot   #-}

-- | The small helpers a hand-written task body uses to name, read and
-- write its files. A task's applicative
-- layer declares its files with 'keyPath', 'readInput' and 'saveToOutKey';
-- its process then reads and writes them without handling a path. These
-- are plain functions over the scheduler's 'getPath', 'readValue' and
-- 'saveValue'.
--
-- Two ways to read an input, by when the reading happens: 'readInput'
-- gives the process an action that reads the whole value, for an input
-- read once at the start; 'keyPath' with 'readValueAt' is for a file the
-- process reads at a moment of its own choosing, one of many in turn, or
-- more than once.
--
-- The applicative layer runs under @ApplicativeDo@ with only an
-- 'Applicative', so its last statement must be a @pure@; that is why
-- 'saveToOutKey' hands back the writer for the process rather than taking
-- the process: a task body reads
--
-- > saveChunk <- saveToOutKey key
-- > pure $ saveChunk $ do
-- >   ...
-- >   pure value
module BFSS.Build.KeyPath
  ( KeyPath (..)
  , keyPath
  , keyPaths
  , readValueAt
  , saveValueAt
  , readInput
  , readInputs
  , saveToOutKey
  , saveToOutKeys
  , declareOutputs
  ) where

import Control.Monad.IO.Class (MonadIO, liftIO)
import Data.Foldable          (for_, toList, traverse_)
import Hyperion               (Process)
import Hyperion.OsPath        (OsPath)
import Hyperion.Scheduler     (FetchesPath, ReadValue (..), SaveValue (..),
                               ValueType, getPath)

-- | A file's key with its path: what 'readValue' and 'saveValue' need.
data KeyPath k = MkKeyPath
  { key  :: k
  , path :: OsPath
  }

-- | Declares a file (an input or an output, as its key's type says) and
-- keeps its key with its path for the process.
keyPath :: (Applicative f, FetchesPath k f) => k -> f (KeyPath k)
keyPath key = do
  path <- getPath key
  pure MkKeyPath { key = key, path = path }

-- | 'keyPath' over a list, a map or any other traversable of keys, giving
-- the files in the same shape.
keyPaths :: (Traversable t, Applicative f, FetchesPath k f) => t k -> f (t (KeyPath k))
keyPaths = traverse keyPath

-- | Reads the value of a declared file.
readValueAt :: (MonadIO m, ReadValue k) => KeyPath k -> m (ValueType k)
readValueAt file = liftIO (readValue file.key file.path)

-- | Writes the value of a declared file.
saveValueAt :: (MonadIO m, SaveValue k) => KeyPath k -> ValueType k -> m ()
saveValueAt file value = liftIO (saveValue file.key file.path value)

-- | Declares an input and gives the process the action that reads it.
readInput :: (Applicative f, FetchesPath k f, ReadValue k) => k -> f (Process (ValueType k))
readInput = fmap readValueAt . keyPath

-- | 'readInput' for several inputs of one kind, in any traversable shape;
-- the values come back in the same shape.
readInputs :: (Traversable t, Applicative f, FetchesPath k f, ReadValue k) => t k -> f (Process (t (ValueType k)))
readInputs = fmap (traverse readValueAt) . keyPaths

-- | Declares a task's one output and gives the process the writer that
-- runs a producer of the value and saves it there.
saveToOutKey :: (Applicative f, FetchesPath k f, SaveValue k) => k -> f (Process (ValueType k) -> Process ())
saveToOutKey key = do
  file <- keyPath key
  pure $ \produce -> do
    value <- produce
    saveValueAt file value

-- | Declares a task's outputs of one kind and gives the process the writer
-- that runs a producer of each output's value, as a function of its key,
-- and saves them all.
saveToOutKeys :: (Foldable t, Applicative f, FetchesPath k f, SaveValue k) => t k -> f (Process (k -> ValueType k) -> Process ())
saveToOutKeys keys = do
  files <- keyPaths (toList keys)
  pure $ \produce -> do
    valueOf <- produce
    for_ files $ \file -> saveValueAt file (valueOf file.key)

-- | Declares files as outputs of a task that writes them by other means,
-- or that only stands for them and has nothing to run.
declareOutputs :: (Foldable t, Applicative f, FetchesPath k f) => t k -> f ()
declareOutputs = traverse_ getPath
