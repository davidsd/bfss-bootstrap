{-# LANGUAGE StandaloneDeriving #-}
{-# LANGUAGE ScopedTypeVariables #-}
{-# LANGUAGE TypeApplications #-}
{-# OPTIONS_GHC -fplugin=Hyperion.Static.Plugin #-}
{-# LANGUAGE DataKinds             #-}
{-# LANGUAGE DeriveAnyClass        #-}
{-# LANGUAGE DerivingStrategies    #-}
{-# LANGUAGE DuplicateRecordFields #-}
{-# LANGUAGE NoFieldSelectors      #-}
{-# LANGUAGE OverloadedRecordDot   #-}
{-# LANGUAGE OverloadedStrings     #-}
{-# LANGUAGE PatternSynonyms       #-}
{-# LANGUAGE StaticPointers        #-}
{-# LANGUAGE TypeAbstractions      #-}

-- | A polynomial SDP is an SDP whose matrix entries are polynomials in traces:
-- linear combinations of products of expectation values, before any has a
-- number. A scan operator is a single trace that the relations are not
-- allowed to eliminate, so that it can be given a value or be the objective.
--
-- This module has the SDP's key (level, chunk size, scan operators and
-- type), the kinds of positive-matrix block it has, and the directory it is
-- written to. Everything else about SDPs lives in "BFSS.PolySdp.Format" (the
-- files), "BFSS.PolySdp.Assembly" (writing one) and "BFSS.Bound" (turning one
-- into a bound for SDPB).
module BFSS.PolySdp
  ( PolySdpKey (..)
  , PolySdpType (..)
  , PositiveMatrixType (..)
  , CParity (..)
  , polySdpTypeSlug
  , positiveMatrixTypeSlug
  ) where

import BFSS.ToRelativePath        (ToRelativePath (..))
import BFSS.ChargeConjugation     (CParity (..))
import BFSS.Level                 (Level, levelSlug)
import BFSS.Tr                    (Tr, scanOpsSlug)
import Data.Aeson                 (FromJSON, ToJSON)
import Data.Binary                (Binary)
import Data.Store                 (Store)
import Data.String                (fromString)
import GHC.Generics               (Generic)
import Hyperion                   (Static (..))
import Hyperion.OsPath            ((</>))
import Hyperion.OsString          (OsString)
import Math.Bn.Weight             (Weight, weightSlug)
import Math.ToMath                (ToMath (..))

data PolySdpType
  = NormPositivity
  | AdjointGapBound (Weight 4)
    -- | The norm-positivity SDP with the fermion-bound localizing blocks
    -- added ('FermionBoundMatrix'), a stronger SDP than 'NormPositivity'.
  | NormPositivityFermionBound
  deriving (Eq, Ord, Show, Generic, Binary, Store, ToJSON, FromJSON)

-- | The kinds of positive-matrix block of an SDP. The matrix-valued operators of a
-- weight ('BFSS.Level.matrixOpsForLevel') give two inner-product blocks,
-- the Gram matrices of their C-even and C-odd combinations
-- ('BFSS.ChargeConjugation.positivitySectorBases'), between which every
-- inner product vanishes. An adjoint gap bound adds the adjoint positivity
-- block of its weight, split the same way
-- ('BFSS.ChargeConjugation.adjointSectorBases'). A fermion-bound SDP adds
-- one localizing block per weight, @4 tr(Ψ.Ψ) <A,B> - <A, B Ψ.Ψ>@ over the
-- open operators up to level (l-3)/2, against l/2 for the other blocks
-- ('BFSS.PositivityBlocks.fermionBoundBases'), not split by C.
data PositiveMatrixType
  = InnerProductMatrix (Weight 4) CParity
  | AdjointPositivityMatrix (Weight 4) CParity
  | FermionBoundMatrix (Weight 4)
  deriving (Eq, Ord, Show, Generic, Binary, Store, ToJSON, FromJSON, ToMath)

polySdpTypeSlug :: PolySdpType -> OsString
polySdpTypeSlug NormPositivity = "norm_positivity"
polySdpTypeSlug (AdjointGapBound lambda) =
  "adjoint_gap_" <> weightSlug lambda
polySdpTypeSlug NormPositivityFermionBound = "norm_positivity_fermion_bound"

-- | A file-name-safe name for a positive-matrix block type.
positiveMatrixTypeSlug :: PositiveMatrixType -> OsString
positiveMatrixTypeSlug (InnerProductMatrix lambda parity) =
  "inner_product_" <> weightSlug lambda <> case parity of
    Even -> "_c_even"
    Odd  -> "_c_odd"
positiveMatrixTypeSlug (AdjointPositivityMatrix lambda parity) =
  "adjoint_positivity_" <> weightSlug lambda <> case parity of
    Even -> "_c_even"
    Odd  -> "_c_odd"
positiveMatrixTypeSlug (FermionBoundMatrix lambda) =
  "fermion_bound_" <> weightSlug lambda

-- | An SDP: everything that decides what is in it.
data PolySdpKey = MkPolySdpKey
  { level       :: Level
  , chunkSize   :: Int
  , scanOps     :: [Tr]
  , polySdpType :: PolySdpType
  } deriving (Eq, Ord, Show, Generic, Binary, Store, ToJSON, FromJSON, Static Binary)

-- | The SDP directory: @info.bin@, @info.json@ and the chunk files
-- ("BFSS.PolySdp.Format").
instance ToRelativePath PolySdpKey where
  toRelativePath (MkPolySdpKey level chunkSize scanOps polySdpType) =
    "poly_sdps"
    </> levelSlug level
    </> scanOpsSlug scanOps
    </> "chunk_size_" <> fromString (show chunkSize)
    </> polySdpTypeSlug polySdpType
    </> ("bfss_" <> levelSlug level)
