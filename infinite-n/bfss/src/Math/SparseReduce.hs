{-# LANGUAGE NoFieldSelectors    #-}
{-# LANGUAGE OverloadedRecordDot #-}

-- | Solving linear equations over the rationals whose unknowns are any
-- ordered terms, by the sparse row reduction of "SparseRREF": the terms
-- become the columns of a matrix in a given order, each equation a row,
-- and every pivot row of the reduced matrix gives the value of the term it
-- pivots on in terms of the columns after it.
--
-- Two entry points share the code. 'sparseReduce' takes the equations
-- as a list and returns the solution as a map: the kinematic groups and the
-- tests. 'sparseReduceRows'
-- is for a system too large to hold at once: the caller delivers the
-- equations one at a time (having collected their terms beforehand) and
-- reads each solved term's value from the reduced matrix on request, so
-- that the Haskell side holds the terms, one equation and one row at a
-- time.
module Math.SparseReduce
  ( sparseReduce
  , sparseReduceRows
  ) where

import Bootstrap.Math.FreeVect (FreeVect)
import Bootstrap.Math.FreeVect qualified as FreeVect
import Control.Monad           (forM_)
import Data.List               (sortBy)
import Data.Map.Strict         (Map)
import Data.Map.Strict         qualified as Map
import Data.Set                (Set)
import Data.Set                qualified as Set
import SparseRREF.SparseMatrix (Pivot (..), PivotSearch (..),
                                RowReduction (pivots), RrefOptions (..),
                                readReducedRow, withRowReduction)
import System.IO.Unsafe        (unsafePerformIO)

-- | The terms of a system as the columns of its matrix: numbered in the
-- given order, with the columns of the terms that may not be solved for.
data Columns b = MkColumns
  { indexOfTerm :: Map b Int
  , termAtIndex :: Map Int b
  , notSolvable :: Set Int
  }

columnsOf :: Ord b => (b -> b -> Ordering) -> (b -> Bool) -> Set b -> Columns b
columnsOf order maySolveFor terms = MkColumns
  { indexOfTerm = Map.fromList (zip sorted [0 ..])
  , termAtIndex = Map.fromList (zip [0 ..] sorted)
  , notSolvable = Set.fromList [ column | (column, term) <- zip [0 ..] sorted, not (maySolveFor term) ]
  }
  where
    sorted = sortBy order (Set.toList terms)

-- | An equation as a row: its terms replaced by their columns, in column
-- order. Every term of the equation must be among the columns.
rowOf :: Ord b => Columns b -> FreeVect b Rational -> [(Int, Rational)]
rowOf columns equation =
  Map.toAscList (Map.fromList entries)
  where
    entries = [ (columns.indexOfTerm Map.! term, coefficient) | (term, coefficient) <- FreeVect.toList equation ]

-- | The value of the term a reduced row pivots on: the row's other
-- entries, negated, with their terms back in place of the columns.
valueOf :: Ord b => Columns b -> Int -> [(Int, Rational)] -> FreeVect b Rational
valueOf columns pivotColumn row =
  FreeVect.fromList
    [ (columns.termAtIndex Map.! column, negate coefficient)
    | (column, coefficient) <- row
    , column /= pivotColumn ]

-- | Solves equations delivered one at a time. The terms must be every
-- term that occurs in any equation and the count the number of equations
-- delivered; the delivery is run once and must call the action it is
-- given on each equation in turn. The solved terms are then handed to the
-- reader, each with an action that reads its value from the reduced
-- matrix, in no particular order; those actions are valid only inside the
-- reader, while the matrix is alive.
sparseReduceRows
  :: Ord b
  => RrefOptions
  -> (b -> b -> Ordering)
     -- ^ the column order: the first terms are the ones solved for
  -> (b -> Bool)
     -- ^ whether a term may be solved for
  -> Set b
     -- ^ every term of the equations
  -> Int
     -- ^ the number of equations
  -> ((FreeVect b Rational -> IO ()) -> IO ())
     -- ^ delivers every equation to the action it is given
  -> ([(b, IO (FreeVect b Rational))] -> IO a)
     -- ^ reads the solution
  -> IO a
sparseReduceRows opts order maySolveFor terms numEquations deliverEquations readSolution =
  withRowReduction options numEquations (Set.size terms) insertRows $ \reduction ->
    readSolution
      [ (columns.termAtIndex Map.! pivot.column, valueOf columns pivot.column <$> readReducedRow reduction pivot.row)
      | pivot <- reduction.pivots ]
  where
    columns = columnsOf order maySolveFor terms
    options = opts { excludedColumns = columns.notSolvable, pivotSearch = LeftmostPivots }
    insertRows insert = deliverEquations (insert . rowOf columns)

-- | Solves a list of equations: the solved terms with their values.
sparseReduce
  :: Ord b
  => RrefOptions
  -> (b -> b -> Ordering)
  -> (b -> Bool)
  -> [FreeVect b Rational]
  -> Map b (FreeVect b Rational)
sparseReduce opts order maySolveFor equations =
  unsafePerformIO $
    sparseReduceRows opts order maySolveFor terms (length equations) (forM_ equations) $ \solved ->
      Map.fromList <$> mapM readSolved solved
  where
    terms = Set.unions [ Map.keysSet (FreeVect.toMap equation) | equation <- equations ]
    readSolved (term, readValue) = do
      value <- readValue
      pure (term, value)
{-# NOINLINE sparseReduce #-}
