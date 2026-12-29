{-# LANGUAGE TemplateHaskell #-}

-- | Template Haskell for "Math.Bn.Fusion": puts the files of the fusion
-- matrices into the program.
module Math.Bn.FusionPathTH
  ( mkHasFusionPathInstance
  ) where

import Data.FileEmbed       (embedFileIfExists, makeRelativeToProject, strToExp)
import Data.Store           (decodeEx)
import Language.Haskell.TH  (Body (NormalB), Clause (Clause),
                             Dec (FunD, InstanceD), Exp (AppE, VarE),
                             Name, Pat (WildP), Q, TyLit (NumTyLit),
                             Type (AppT, ConT, LitT), mkName, nameBase)

fusionRelPath :: Name -> Name -> Integer -> FilePath
fusionRelPath r1 r2 n =
  "data/fusion_" ++ nameBase r1 ++ "_" ++ nameBase r2 ++ "_" ++ show n ++ ".store"

-- | Where @bfss-util fusion@ writes the file: in the folder it is run in, so
-- that no path of the machine that compiled the program is in it.
fusionPathExp :: Name -> Name -> Integer -> Q Exp
fusionPathExp r1 r2 n = strToExp (fusionRelPath r1 r2 n)

fusionBytesExp :: Name -> Name -> Integer -> Q Exp
fusionBytesExp r1 r2 n =
  makeRelativeToProject (fusionRelPath r1 r2 n) >>= embedFileIfExists

mkHasFusionPathInstance :: Name -> Name -> Name -> Integer -> Q [Dec]
mkHasFusionPathInstance className r1 r2 n = do
  pathExp <- fusionPathExp r1 r2 n
  bytesExp <- fusionBytesExp r1 r2 n
  let instanceHead =
        AppT (AppT (AppT (ConT className) (ConT r1)) (ConT r2)) (LitT (NumTyLit n))
      pathFun =
        FunD (mkName "fusionDataPath")
          [Clause [WildP] (NormalB pathExp) []]
      maybeBody =
        AppE
          (AppE (VarE 'fmap) (VarE 'decodeEx))
          bytesExp
      maybeFun =
        FunD (mkName "maybeFusionDataMap")
          [Clause [] (NormalB maybeBody) []]
  pure [InstanceD Nothing [] instanceHead [pathFun, maybeFun]]
