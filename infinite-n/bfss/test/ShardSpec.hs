{-# LANGUAGE OverloadedRecordDot #-}

-- | The operator counts against the enumeration, and the shards of a level
-- against its orbits.
module ShardSpec (tests) where

import BFSS.KinematicSolution (kinematicEquationGroup, kinematicEquationGroupSizeBound)
import BFSS.Level             (Level)
import BFSS.Op                (StringDihedralOrbit (..), countSingletOps,
                               singletOpsFromLetters, stringCyclicOrbit,
                               stringDihedralOrbit, stringDihedralOrbitsAtLevel,
                               stringsAtLevel)
import BFSS.Shard             (Shard (..), shardCount, shardOfOrbit,
                               shardOfString, shardOrbits, shardsAtLevel)
import Bootstrap.Math.HalfInteger (isOddInteger)
import Control.Monad          (forM_)
import Data.Sequence          qualified as Seq
import Data.Set               qualified as Set
import Test.Tasty             (TestTree, testGroup)
import Test.Tasty.HUnit       (assertBool, assertEqual, testCase)

orbitsAtLevel :: Level -> [StringDihedralOrbit]
orbitsAtLevel = Set.toList . stringDihedralOrbitsAtLevel . fromIntegral

tests :: TestTree
tests = testGroup "Shard"
  [ testCase "countSingletOps equals the number of enumerated singlet operators, every orbit through level 9" $
      forM_ [1 .. 9] $ \l -> forM_ (orbitsAtLevel l) $ \orbit ->
        assertEqual (show orbit) (toInteger (length (singletOpsFromLetters orbit.representative))) (countSingletOps orbit.representative)
  , testCase "countSingletOps is the same on every rotation of a string, level 8" $
      forM_ (orbitsAtLevel 8) $ \orbit ->
        forM_ (Set.toList (stringCyclicOrbit orbit.representative)) $ \letters ->
          assertEqual (show letters) (countSingletOps orbit.representative) (countSingletOps letters)
  , testCase "kinematicEquationGroupSizeBound is exact at even levels and an upper bound at odd ones, through level 8" $
      forM_ [1 .. 8] $ \l -> forM_ (orbitsAtLevel l) $ \orbit -> do
        let actual = toInteger (length (kinematicEquationGroup orbit)); bound = kinematicEquationGroupSizeBound orbit
        if isOddInteger (fromIntegral l)
          then assertBool (show (orbit, actual, bound)) (bound >= actual)
          else assertEqual (show orbit) actual bound
  , testCase "the shards of a level cover every orbit once and are at most shardCount, levels 1 to 13" $
      forM_ [1 .. 13] $ \l -> do
        let shards = shardsAtLevel l
            covered = concatMap snd shards
        assertEqual ("orbits of level " <> show l) (orbitsAtLevel l) covered
        assertBool ("shard count at level " <> show l) (length shards <= shardCount l)
        forM_ shards $ \(shard, orbits) -> do
          assertEqual "shard level" l shard.level
          assertEqual ("shardOrbits " <> show shard) orbits (shardOrbits shard)
  , testCase "shardOfString is the shard whose orbits hold the string's orbit, every string through level 9" $
      forM_ [1 .. 9] $ \l -> forM_ (filter (not . Seq.null) (stringsAtLevel (fromIntegral l))) $ \letters -> do
        let shard = shardOfString letters
            orbit = stringDihedralOrbit letters
        assertEqual (show letters) l shard.level
        assertBool (show letters) (orbit `elem` shardOrbits shard)
        assertEqual (show letters) shard (shardOfOrbit orbit)
  ]
