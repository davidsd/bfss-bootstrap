{-# LANGUAGE DataKinds            #-}
{-# LANGUAGE DeriveAnyClass       #-}
{-# LANGUAGE DerivingStrategies   #-}
{-# LANGUAGE LambdaCase           #-}
{-# LANGUAGE TypeApplications     #-}
{-# LANGUAGE TypeFamilies         #-}
{-# LANGUAGE UndecidableInstances #-}

-- | Representations of Bn, each with a basis of weight vectors: the vector
-- representation, the generators, and tensor products of two
-- representations.
module Math.Bn.Representation
  ( HasBasis (..)
  , Vector (..)
  , dotVector
  , conjugateVector
  , Generator (..)
  , cartanGenerators
  , conjugateGenerator
  , dotGenerator
  , Representation (..)
  , action
  , HasHighestWeight (..)
  , lieCommutator
  , positiveRootVectors
  , rho
  , casimirAction
  , casimirAction'
  , casimirEigenvalue
  , type (⊗) ( (:⊗) )
  , tensorAction
  , weightSpaceMap
  ) where

import Bootstrap.Math.FreeVect    (FreeVect, mapBasis, vec, (*^))
import Bootstrap.Math.FreeVect    qualified as FreeVect
import Bootstrap.Math.VectorSpace qualified as VS
import Control.Monad              (guard)
import Data.Aeson                 (FromJSON, ToJSON)
import Data.Binary                (Binary)
import Data.Foldable              qualified as Foldable
import Data.List.Extra            qualified as List
import Data.Map.Strict            (Map)
import Data.Map.Strict            qualified as Map
import Data.MemoTrie              (HasTrie (..))
import Data.Proxy                 (Proxy (..))
import Data.Store                 (Store)
import GHC.Generics               (Generic)
import GHC.TypeNats               (KnownNat, natVal)
import Linear.V                   (V)
import Math.Bn.Weight             (HasWeight (..), Weight (..), dotWeight,
                                   isPositiveWeight, toNaturalBasis)
import Math.FreeVectUtil          (basisVector, generateV, liftActionFreeVect)

class HasBasis v where
  basis :: [v]

-- | A weight vector for the vector representation of Bn. The integer
-- index can run from -n to +n.
newtype Vector n = MkVector Int
  deriving (Eq, Ord, Enum)
  deriving newtype (Binary, Store, ToJSON, FromJSON)

instance Show (Vector n) where
  show (MkVector i) = "v[" <> show i <> "]"

instance KnownNat n => Bounded (Vector n) where
  minBound = MkVector (-fromIntegral (natVal @n Proxy))
  maxBound = MkVector (fromIntegral (natVal @n Proxy))

instance HasTrie (Vector n) where
  newtype (Vector n :->: a) = VectorTrie (Int :->: a)
  trie f = VectorTrie (trie (f . MkVector))
  untrie (VectorTrie t) (MkVector i) = untrie t i
  enumerate (VectorTrie t) =
    [ (MkVector i, a) | (i, a) <- enumerate t ]

instance KnownNat n => HasBasis (Vector n) where
  basis = List.enumerate

instance KnownNat n => HasWeight Vector n where
  weight (MkVector i)
    | i > 0 = MkWeight $ basisVector (i - 1)
    | i < 0 = MkWeight $ -basisVector (-i - 1)
    | otherwise = MkWeight VS.zero

dotVector :: Vector n -> Vector n -> Rational
dotVector = \cases
  (MkVector 0) (MkVector 0) -> 1
  (MkVector i) (MkVector j)
    | i == -j -> 2
    | otherwise -> 0

-- | Note: Conjugation. A real representation V of a compact Lie group G admits
-- both an invariant bilinear form B(u,v) and a sequilinear Hermitian form <u,v>
-- (linear in the second argument and complex antilinear in the first argument).
-- From these objects one can define a complex anti-linear G-homomorphism J by
-- B(J(u),v)=<u,v> By adjusting the normalization of B and/or <.,.>, we can
-- ensure that J^2=+-1. In a real representation, J squares to 1, and we can
-- interpret it as complex conjugation.
--
-- Because e^{i h} is in G, where h is a Cartan generator, by
-- complex-anti-linearity, J must negate the eigenvalues of h, i.e. it negates
-- weights. Consequently, acting on a weight vector with weight mu, it returns a
-- weight vector with weight -mu. (Note that in representations like the Vector
-- and Spinor where each weight-space is 1-dimensional, this determines the
-- conjugation map up to a diagonal matrix.)
--
-- Now in our basis for the Vector representation, it turns out that the
-- Hermitian norm of (MkVector i) is 2 if i/=0, and 1 otherwise. This determines
-- the conjugation map J to take MkVector i -> MkVector (-i). In the case of the
-- spinor, the Hermitian pairing is the identity matrix in our basis, so J is
-- equal to +-B-inverse acting on weight-vectors. We take J=B.
conjugateVector :: Vector n -> Vector n
conjugateVector (MkVector i) = MkVector (-i)

-- | Generators of Bn are labeled by a pair of distinct weight
-- vectors. We have the convention that the first weight vector must
-- be greater than the second. Note that this is different from the
-- Mathematica code.
data Generator n = MkGenerator !(Vector n) !(Vector n)
  deriving (Eq, Ord, Show)

instance HasTrie (Vector n) => HasTrie (Generator n) where
  newtype (Generator n :->: a) = GenTrie ((Vector n, Vector n) :->: a)
  trie f = GenTrie $ trie $ \(v1, v2) -> f (MkGenerator v1 v2)
  untrie (GenTrie t) (MkGenerator v1 v2) = untrie t (v1, v2)
  enumerate (GenTrie t) = [ (MkGenerator v1 v2, a) | ((v1, v2), a) <- enumerate t ]

-- | A smart constructor for Generator
mkGenerator :: Vector n -> Vector n -> FreeVect (Generator n) Rational
mkGenerator u v
  | u > v = vec (MkGenerator u v)
  | u < v = - vec (MkGenerator v u)
  | otherwise = 0

cartanGenerators :: KnownNat n => V n (FreeVect (Generator n) Rational)
cartanGenerators = generateV $ \i -> (1 / 2) *^ mkGenerator (MkVector (i + 1)) (MkVector (-(i + 1)))

generators :: KnownNat n => [Generator n]
generators = do
  u <- basis
  v <- basis
  guard (u > v)
  pure $ MkGenerator u v

conjugateGenerator :: Generator n -> Generator n
conjugateGenerator (MkGenerator u v) = MkGenerator (conjugateVector v) (conjugateVector u)

-- | A B_n-invariant inner product in which the Cartan generators have norm 1.
dotGenerator :: Generator n -> Generator n -> Rational
dotGenerator (MkGenerator u v) (MkGenerator x y) =
  -(dotVector u x * dotVector v y - dotVector u y * dotVector v x)

instance KnownNat n => HasWeight Generator n where
  weight (MkGenerator u v) = weight u + weight v

class (KnownNat n, Ord (v n)) => Representation v n where
  generatorAction :: Generator n -> v n -> FreeVect (v n) Rational

class HasHighestWeight n v where
  highestWeight :: Proxy (v n) -> Weight n

instance KnownNat n => Representation Vector n where
  generatorAction (MkGenerator u v) w = dotVector v w *^ vec u - dotVector u w *^ vec v

instance KnownNat n => HasHighestWeight n Vector where
  highestWeight _ = MkWeight $ basisVector 0

action
  :: Representation v n
  => FreeVect (Generator n) Rational
  -> FreeVect (v n) Rational
  -> FreeVect (v n) Rational
action = liftActionFreeVect generatorAction

lieCommutator :: Generator n -> Generator n -> FreeVect (Generator n) Rational
lieCommutator (MkGenerator u v) (MkGenerator x y) =
  dotVector v x *^ mkGenerator u y
    - dotVector u x *^ mkGenerator v y
    - dotVector v y *^ mkGenerator u x
    + dotVector u y *^ mkGenerator v x

instance KnownNat n => Representation Generator n where
  generatorAction = lieCommutator

instance KnownNat n => HasHighestWeight n Generator where
  highestWeight _ = MkWeight $ basisVector 0 + basisVector 1

instance KnownNat n => HasBasis (Generator n) where
  basis = generators

positiveRootVectors :: KnownNat n => [Generator n]
positiveRootVectors = filter (isPositiveWeight . weight) basis

-- | Half the sum of the positive roots
rho :: KnownNat n => Weight n
rho = sum (map weight positiveRootVectors) / 2

-- | An expression for the Casimir operator in terms of a product of
-- raising times lowering operators, useful for computing the Casimir
-- eigenvalue, and also needed in the ABRR equation.
casimirAction :: Representation v n => v n -> FreeVect (v n) Rational
casimirAction v = hSq + 2 *^ hRho + posRootSum
  where
    hSq = sum $ do
      h <- Foldable.toList cartanGenerators
      pure $ action h (action h (vec v))

    hRho = sum $ liftA2 (*^) (toNaturalBasis rho) $ fmap (\h -> action h (vec v)) cartanGenerators

    posRootSum = sum $ do
      ea <- positiveRootVectors
      pure $
        (2 / dotGenerator (conjugateGenerator ea) ea) *^
          action (vec (conjugateGenerator ea)) (action (vec ea) (vec v))

-- | A simpler presentation of the Casimir operator in terms of a sum
-- over all the basis vectors. These two actions should agree.
casimirAction' :: Representation v n => v n -> FreeVect (v n) Rational
casimirAction' v = rootSum
  where
    rootSum = sum $ do
      ea <- basis
      pure $
        (1 / dotGenerator (conjugateGenerator ea) ea) *^
          action (vec (conjugateGenerator ea)) (action (vec ea) (vec v))

casimirEigenvalue :: forall n v . (HasHighestWeight n v, Representation v n) => Proxy (v n) -> Rational
casimirEigenvalue p = dotWeight (highestWeight p) (highestWeight p + 2 * rho)

data (⊗) a b n = !(a n) :⊗ !(b n)
  deriving (Eq, Ord, Show, Generic, Store)

infixr 7 :⊗

instance (HasTrie (a n), HasTrie (b n)) => HasTrie ((⊗) a b n) where
  newtype ((⊗) a b n :->: x) = TensorTrie ((a n, b n) :->: x)
  trie f = TensorTrie $ trie $ \(an, bn) -> f (an :⊗ bn)
  untrie (TensorTrie t) (an :⊗ bn) = untrie t (an, bn)
  enumerate (TensorTrie t) = [ (an :⊗ bn, x) | ((an, bn), x) <- enumerate t ]

instance (Representation r1 n, Representation r2 n) => Representation (r1 ⊗ r2) n where
  generatorAction g (u :⊗ v) =
    mapBasis (:⊗ v) (generatorAction g u)
      + mapBasis (u :⊗) (generatorAction g v)

instance (HasWeight r1 n, HasWeight r2 n) => HasWeight (r1 ⊗ r2) n where
  weight (u :⊗ v) = weight u + weight v

instance (HasBasis (r1 n), HasBasis (r2 n)) => HasBasis ((r1 ⊗ r2) n) where
  basis = do
    x1 <- basis
    x2 <- basis
    pure $ x1 :⊗ x2

tensorAction
  :: (Representation r1 n, Representation r2 n)
  => (Generator ⊗ Generator) n
  -> (r1 ⊗ r2) n
  -> FreeVect ((r1 ⊗ r2) n) Rational
tensorAction (x :⊗ y) (u :⊗ v) =
  FreeVect.multiplyWith (:⊗)
    (generatorAction x u)
    (generatorAction y v)

weightSpaceMap :: (HasBasis (r n), HasWeight r n) => Map (Weight n) [r n]
weightSpaceMap = Map.fromListWith (<>) $ do
  v <- basis
  pure (weight v, [v])
