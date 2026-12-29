{-# OPTIONS_GHC -fplugin=Hyperion.Static.Plugin #-}
{-# LANGUAGE DeriveAnyClass      #-}
{-# LANGUAGE DerivingStrategies  #-}
{-# LANGUAGE LambdaCase          #-}
{-# LANGUAGE NoFieldSelectors    #-}
{-# LANGUAGE OverloadedRecordDot #-}
{-# LANGUAGE StaticPointers      #-}

-- | Symmetric matrices given by their entries that are not zero, on and above
-- the diagonal. Rows and columns are counted from 1.
module Math.SparseSymmetricMatrix
  ( SparseSymmetricMatrix (..)
  , toMatrix
  , fromMatrix
  ) where

import Data.Store            (Store)
import Data.Binary     (Binary)
import Data.Map.Strict (Map)
import Data.Map.Strict qualified as Map
import Data.Matrix     (Matrix)
import Data.Matrix     qualified as Matrix
import GHC.Generics    (Generic)
import Hyperion        (Static)

data SparseSymmetricMatrix a = MkSparseSymmetricMatrix
  { rows     :: Int
  , cols     :: Int
  , elements :: Map (Int, Int) a
  }
  deriving stock (Eq, Ord, Show, Functor, Foldable, Traversable, Generic)
  deriving anyclass (Binary, Store, Static Binary)

toMatrix :: Num a => SparseSymmetricMatrix a -> Matrix a
toMatrix sparseMat =
  Matrix.matrix sparseMat.rows sparseMat.cols $
    flip (Map.findWithDefault 0) sparseMat.elements . \case
      (i, j)
        | i <= j -> (i, j)
        | otherwise -> (j, i)

fromMatrix :: (Num a, Eq a) => Matrix a -> SparseSymmetricMatrix a
fromMatrix mat = MkSparseSymmetricMatrix
  { rows = rows
  , cols = cols
  , elements = Map.fromList $ do
      i <- [1 .. rows]
      j <- [1 .. cols]
      let elt = mat Matrix.! (i, j)
      if i <= j && elt /= 0
        then pure ((i, j), elt)
        else []
  }
  where
    rows = Matrix.nrows mat
    cols = Matrix.ncols mat
