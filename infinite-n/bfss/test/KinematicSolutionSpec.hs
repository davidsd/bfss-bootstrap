{-# LANGUAGE OverloadedRecordDot #-}
-- | The kinematic stage's slicing ('BFSS.Build.KinematicSolution'): the
-- row reduction gives the same solution on one thread and on several, the
-- relation chunks of an orbit (cyclicity and charge conjugation sliced
-- apart) cover its equations once and in order,
-- solving a level from slices the way the group tasks do gives the
-- in-process solution, and the group's equations, one charge-conjugation
-- equation per family of operators, have the rank of the equations of every
-- operator. Every relation of every operator vanishes under the solution, also
-- those that the groups leave out. This goes up to level 8. Level 10 is too
-- large for a test.
module KinematicSolutionSpec
  ( tests
  ) where

import BFSS.Build.KinematicSolution (KinematicEquationKind (..),
                                     KinematicGroupKey (..),
                                     KinematicRelationsChunkKey (..),
                                     KinematicRelationsChunkSize (..),
                                     kinematicRelationsChunkEquations,
                                     kinematicRelationsChunkKeys)
import BFSS.ChargeConjugation       (chargeConjugationEquation)
import BFSS.Cyclicity               (cyclicityEquation)
import BFSS.KinematicSolution       (KinematicEquation (..), kinematicEquation,
                                     kinematicEquationGroup, kinematicSolutionLevel,
                                     normalizeDoubleTrace, solveKinematicEquations,
                                     substituteKinematicSolutionMultiTr)
import BFSS.Level                   (Level (..))
import BFSS.Op                      (singletOpsAtLevel,
                                     stringDihedralOrbitsAtLevel)
import BFSS.Tr                      (fromSingleTr)
import BFSS.Util                    (mapTerms)
import Bootstrap.Math.MonoidRing    qualified as MonoidRing
import Control.Monad                (forM_)
import Data.List.Extra              (chunksOf)
import Data.Map.Strict              qualified as Map
import Data.Set                     qualified as Set
import SparseRREF.SparseMatrix      (Threads (..))
import Test.Tasty                   (TestTree, testGroup)
import Test.Tasty.HUnit             (assertEqual, testCase)

tests :: TestTree
tests = testGroup "KinematicSolution"
  [ testCase "solving a group on several threads gives the one-thread solution, every orbit of levels 7 and 8" $
      forM_ [7, 8] $ \level ->
        forM_ (Set.toList (stringDihedralOrbitsAtLevel level)) $ \orbit -> do
          let relations = map kinematicEquation (kinematicEquationGroup orbit)
          assertEqual (show orbit)
            (solveKinematicEquations (NumThreads 1) relations)
            (solveKinematicEquations (NumThreads 4) relations)

  , testCase "the relation chunks of an orbit cover its equations once, in order" $
      forM_ [1, 7, 40, 1000] $ \size ->
        forM_ (Set.toList (stringDihedralOrbitsAtLevel 7)) $ \orbit -> do
          let keys = kinematicRelationsChunkKeys (MkKinematicRelationsChunkSize size) (MkKinematicGroupKey 7 orbit)
              indicesOf kind = [ key.chunkIndex | key <- keys, key.kind == kind ]
          assertEqual ("equations, chunk size " <> show size <> ", orbit " <> show orbit)
            (kinematicEquationGroup orbit) (concatMap kinematicRelationsChunkEquations keys)
          forM_ [CyclicityEquations, ChargeConjugationEquations] $ \kind ->
            assertEqual ("chunk indices of " <> show kind <> ", chunk size " <> show size <> ", orbit " <> show orbit)
              [1 .. length (indicesOf kind)] (indicesOf kind)

  , testCase "solving a level from slices, as the group tasks do, gives the in-process solution" $
      forM_ [1 .. 6 :: Integer] $ \level -> do
        let
          fromSlices =
            kinematicSolutionLevel (fromInteger (level - 1))
            <> foldMap solveOrbit (Set.toList (stringDihedralOrbitsAtLevel (fromInteger level)))
          solveOrbit orbit =
            normalizeDoubleTrace (kinematicSolutionLevel (fromInteger (level - 3))) $
            solveKinematicEquations (NumThreads 1) $
            map kinematicEquation $
            concatMap kinematicRelationsChunkEquations $
            kinematicRelationsChunkKeys 3 (MkKinematicGroupKey (MkLevel level) orbit)
        assertEqual ("level " <> show level) (kinematicSolutionLevel (fromInteger level)) fromSlices

  , testCase "one charge-conjugation equation per family of operators leaves every group's rank unchanged" $
      forM_ [3, 5, 7 :: Integer] $ \level ->
        forM_ (Set.toList (stringDihedralOrbitsAtLevel (fromInteger level))) $ \orbit -> do
          let
            ops = [ op | CyclicityEquation op <- kinematicEquationGroup orbit ]
            rank rels = Map.size (solveKinematicEquations (NumThreads 1) rels)
          assertEqual ("level " <> show level <> ", orbit " <> show orbit)
            (rank (map cyclicityEquation ops <> map chargeConjugationEquation ops))
            (rank (map kinematicEquation (kinematicEquationGroup orbit)))

  , testCase "every relation of every operator vanishes under the kinematic solution, levels 2 to 6" $
      -- The groups leave out most charge-conjugation relations, at even
      -- levels all of them. And the solve ignores a combination of relations
      -- that has only operators of lower levels: here it has to vanish.
      forM_ [2, 3, 4, 5, 6] $ \level -> mapM_ (assertRelationsVanish level) (singletOpsAtLevel level)

  , testCase "level 8: so do the relations of every 25th operator" $
      forM_ (map head (chunksOf 25 (Set.toList (singletOpsAtLevel 8)))) $ assertRelationsVanish 8
  ]
  where
    assertRelationsVanish level op =
      forM_ [CyclicityEquation op, ChargeConjugationEquation op] $ \equation ->
        assertEqual (show equation) 0 $
          MonoidRing.getMonoidRing $
          mapTerms (substituteKinematicSolutionMultiTr (kinematicSolutionLevel level) . either fromSingleTr id) $
          kinematicEquation equation
