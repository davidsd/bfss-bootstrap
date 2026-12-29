{-# LANGUAGE DeriveAnyClass        #-}
{-# LANGUAGE DerivingStrategies    #-}
{-# LANGUAGE DuplicateRecordFields #-}
{-# LANGUAGE NoFieldSelectors      #-}
{-# LANGUAGE OverloadedRecordDot   #-}
{-# LANGUAGE OverloadedStrings     #-}
{-# LANGUAGE StrictData            #-}

-- | The edges of the allowed interval of K at a value of tr X^2, found by
-- bisection. This is for an SDP that has products of K with other traces:
-- with a value for K they are exact, so one solve says whether the SDP allows
-- this K.
--
-- The bisection takes the allowed K to be one interval. What is proved without
-- this is that each K found excluded is excluded.
module BFSS.Bound.Edge
  ( Point (..)
  , Interval (..)
  , Side (..)
  , Edge (..)
  , Bracket (..)
  , findEdges
  ) where

import Data.Aeson      (ToJSON)
import Data.Map.Strict (Map)
import Data.Map.Strict qualified as Map
import Data.Text       (Text)
import Data.Text       qualified as Text
import GHC.Generics    (Generic)

-- | Values of tr X^2 and K.
data Point = MkPoint
  { trXX :: Rational
  , k    :: Rational
  }
  deriving stock (Eq, Ord, Show)

data Interval = MkInterval
  { lower :: Rational
  , upper :: Rational
  }
  deriving stock (Eq, Show)

data Side = Lower | Upper
  deriving stock (Eq, Ord, Show, Generic)
  deriving anyclass (ToJSON)

data Edge = MkEdge
  { trXX :: Rational -- ^ The value of tr X^2.
  , side :: Side
  }
  deriving stock (Eq, Ord, Show, Generic)
  deriving anyclass (ToJSON)

-- | An edge lies between an excluded K and an allowed one. For a lower edge
-- the excluded one is the smaller.
data Bracket = MkBracket
  { excluded :: Rational
  , allowed  :: Rational
  }
  deriving stock (Eq, Show, Generic)
  deriving anyclass (ToJSON)

-- | Both edges at each value of tr X^2 to the given width, or the reason why
-- an edge was not found. Each value comes with an interval whose middle is
-- allowed and beyond which every K is excluded.
--
-- The function says of points whether they are allowed, or why it cannot
-- tell. All bisections advance together, so that it gets the points of one step
-- at once.
findEdges
  :: Monad m
  => Rational
  -> ([Point] -> m (Map Point (Either Text Bool)))
  -> Map Rational Interval
  -> m (Map Edge (Either Text Bracket))
findEdges width areAllowed intervals = do
  answers <- areAllowed (Map.elems middles)
  bisect $ Map.fromList
    [ (MkEdge { trXX = trXX, side = side }, startFrom (answers Map.! (middles Map.! trXX)) interval side)
    | (trXX, interval) <- Map.toList intervals, side <- [Lower, Upper] ]
  where
    middles = Map.mapWithKey (\trXX interval -> MkPoint { trXX = trXX, k = middle interval }) intervals

    middle interval = onGrid ((interval.lower + interval.upper) / 2)

    startFrom answer interval side = do
      middleIsAllowed <- answer
      if middleIsAllowed
        then Right MkBracket
          { excluded = case side of { Lower -> interval.lower; Upper -> interval.upper }
          , allowed  = middle interval }
        else Left ("K = " <> decimal (middle interval) <> ", the middle of the bounds with free products, is excluded. "
          <> "The allowed K may lie on either side of it, or there may be none.")

    bisect brackets
      | null trials = pure brackets
      | otherwise   = do
          answers <- areAllowed (Map.elems trials)
          let narrow edge bracket = case Map.lookup edge trials of
                Nothing    -> Right bracket
                Just point -> do
                  pointIsAllowed <- answers Map.! point
                  pure $ if pointIsAllowed then bracket { allowed = point.k } else bracket { excluded = point.k }
          bisect (Map.mapWithKey (\edge found -> found >>= narrow edge) brackets)
      where
        trials = Map.mapMaybeWithKey (\edge -> either (const Nothing) (nextPoint edge)) brackets

    nextPoint edge bracket
      | abs (bracket.allowed - bracket.excluded) <= width = Nothing
      | otherwise = Just MkPoint
          { trXX = edge.trXX
          , k    = onGrid ((bracket.allowed + bracket.excluded) / 2) }

    -- A K with few digits keeps the numbers in the exact reduction short.
    onGrid k = fromInteger (round (k / grid)) * grid
    grid = width / 100

    decimal k = Text.pack (show (fromRational k :: Double))
