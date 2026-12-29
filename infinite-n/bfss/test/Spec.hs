module Main (main) where

import BinaryStreamSpec      qualified (tests)
import PolySdpFormatSpec     qualified (tests)
import BoundSpec             qualified (tests)
import EdgeSpec              qualified (tests)
import ChainCodeSpec         qualified (tests)
import ChainSpec             qualified (tests)
import PositiveMatricesSpec  qualified (tests)
import ShardSpec             qualified (tests)
import ChargeConjugationSpec qualified (tests)
import DynamicalSolutionSpec qualified (tests)
import KinematicSolutionSpec qualified (tests)
import MultiTrSpec           qualified (tests)
import LazilyDecodedMapSpec  qualified (tests)
import OpSpec                qualified (tests)
import QuotRemSpec           qualified (tests)
import RepresentationSpec    qualified (tests)
import SparseReduceSpec      qualified (tests)
import Test.Tasty            (defaultMain, testGroup)

main :: IO ()
main =
  defaultMain $
    testGroup "bfss"
      [ QuotRemSpec.tests
      , RepresentationSpec.tests
      , ChainSpec.tests
      , ChainCodeSpec.tests
      , ShardSpec.tests
      , PositiveMatricesSpec.tests
      , BinaryStreamSpec.tests
      , PolySdpFormatSpec.tests
      , BoundSpec.tests
      , EdgeSpec.tests
      , LazilyDecodedMapSpec.tests
      , OpSpec.tests
      , SparseReduceSpec.tests
      , MultiTrSpec.tests
      , ChargeConjugationSpec.tests
      , KinematicSolutionSpec.tests
      , DynamicalSolutionSpec.tests
      ]
