# Model file format

Version 1, 2026-10-04. Companion to `docs/DESIGN.md` §2 (the model class), §3.6 (parameters), §4 (primitives and
calculi), §5 (symmetries) and §6 (states).

A model is a text file in `models/`. The engine reads it at run time, so adding a model never needs a recompile or
an engine change (D2, D7). Only the SU(2) BFSS example in §9.1 is verified model data, copied from the old
repository. The other examples show the format; their exact data is written and checked at step 1.

## 1. Principles

1. **Exact.** Every coefficient is a rational number, a declared parameter, or a product of these, with an
   optional phase `i`. Square roots never appear. Where a convention would bring one in, the model is written in
   an unnormalised basis with its exact metric, or with an exactly rescaled parameter (SPURIONS.md §3.2, §4.3).
2. **Calculus-neutral.**
   - Gauge structure may be written in matrix notation (`Tr`, products, commutators), which every gauge calculus
     can evaluate.
   - Global structure is written in index notation with the primitive tensors of §5.
   - The plan step chooses the calculus per factor (DESIGN §4.2). Any conversion it makes must stay exact; if it
     would not, the plan stops and names the term.
3. **Everything declared.** Groups, representations, letters, brackets, operators, symmetries, states and
   observables are all in the file. Nothing about a model lives in engine code (D2).
4. **Checked.** The check step (step 1) verifies the declared algebra, Hermiticity and symmetries, with negative
   controls, before any other step runs.

## 2. Lexical rules

- `#` starts a comment, which runs to the end of the line.
- A statement ends at the end of a line, unless the line ends inside brackets or with an operator (`+ - *`), or the
  next line starts with `+` or `-`.
- **Identifiers:** `[A-Za-z][A-Za-z0-9_]*`. Index names are identifiers bound to a representation by the operator
  that uses them.
- **Distinct names.** Index names may not equal a letter, tensor, operator or parameter name, so that renaming the
  letters (the gate's relabelling check, `docs/FILE_FORMATS.md` §7.3) is unambiguous.
- **Numbers:** integers and rationals `p/q`, with no decimal points. `i` is the imaginary unit.
- **Parameters** appear in coefficients as identifiers, with `*`, `/`, `^` (integer exponents) and parentheses.

## 3. Declarations

| Statement | Meaning |
|---|---|
| `model NAME` | the model's name; must equal the file name without `.model` |
| `parameter NAME : integer\|rational [= VALUE]` | a parameter, with an optional default value; gauge ranks (e.g. `N`) are integer parameters |
| `group NAME : TYPE role=global\|gauge\|flavour` | a group factor; `TYPE` is `Spin(d)`, `SO(n)`, `SU(n)`, `U(n)`, `Sp(n)` or `U(1)`, with integer arguments or integer parameters |
| `rep NAME = GROUP.KIND` | a primitive representation: `vector`, `spinor`, `spinor+`, `spinor-`, `adjoint`, `fundamental`, `antifundamental`, `charge(q)`, `commutant` |
| `letter NAME : boson\|fermion real\|complex rep=(R1, R2, ...) weight=W dagger=+1\|-1 [conjugate=NAME]` | a letter. `weight` sets its cost in the level cutoff (DESIGN §8). `dagger` is the sign of its Hermitian conjugate in the real form. `conjugate` names the conjugate letter of a complex letter |
| `bracket A B = c` | the canonical (anti)commutator coefficient of letters `A` and `B`, contracted with the representations' metrics |
| `tensor NAME[i: R, ...] = ...` | a fixed spectator tensor: exact components, or a closed form built from other tensors |
| `operator NAME[open indices] even\|odd hermitian\|antihermitian\|none = EXPRESSION` | an operator polynomial (§4) |
| `hamiltonian NAME` | declares the Hamiltonian |
| `supercharges NAME` | declares the supercharges; the open index enumerates them. May be absent (bosonic models) |
| `gauge_generators NAME` / `global_generators NAME` / `flavour_generators NAME` | declare the generators |
| `closure {A, B} = EXPRESSION` / `closure [A, B] = EXPRESSION` | an algebra relation the check step must verify exactly, e.g. the supersymmetry algebra |
| `symmetry ...` | a discrete or U(1) symmetry (§6) |
| `observable NAME = EXPRESSION` | an observable, with its normalisation |
| `state NAME { ... }` | a state declaration (§7) |
| `scaling ...` | an optional scaling relation between parameters (§8) |

## 4. Expressions

```text
expression := term { ('+' | '-') term }
term       := [coefficient] factor { factor }
coefficient:= number | parameter | '(' coefficient-expression ')'      # rational, parameters, i
factor     := LETTER '[' indices ']'            # a letter component, e.g. X[I, a]
            | TENSOR '[' indices ']' [ '(' indices ')' ]   # a primitive or fixed tensor; (..) holds spinor indices
            | 'Tr' '(' matrix-product ')'       # matrix notation for adjoint letters
            | '(' expression ')'
matrix-product := matrix-factor { matrix-factor }
matrix-factor  := LETTER '[' global indices ']' | '[' matrix-product ',' matrix-product ']'
```

- **Contraction.** A repeated index is contracted with the metric of its representation: δ for orthogonal, Ω for
  symplectic, the pairing of a representation with its conjugate for unitary. An index appearing once must be an
  open index of the operator.
- **Order.** Products are operator products in the order written. The engine normal-orders them with the declared
  brackets.
- **Matrix notation.** `Tr(...)` takes products of adjoint letters as matrices of the gauge group, written in the
  basis the planner chooses, with exact metric. A fundamental letter closes an open line:
  `Phibar[...] X[...] Phi[...]` contracts gauge indices along the line.

## 5. Primitive tensors

| Name | Meaning |
|---|---|
| `delta[i, j]` | the metric of the representation of `i` and `j` |
| `eps[i, j, ...]` | the alternating tensor of an orthogonal factor (as many indices as the dimension) |
| `epshat[a, b, c]` | `i` times `eps`: the real-form structure constant of SU(2) adjoint components (old convention, Annex A.2.3) |
| `Gamma[I](p, q)` | the Clifford matrix of Spin(d) with vector index `I` and spinor indices `p`, `q` |
| `GammaAS[I, J, ...](p, q)` | the antisymmetrised product of Clifford matrices |
| `Omega[p, q]` | the symplectic form of the fundamental of Sp(n); the real spinor module has none (its antisymmetric invariants are `Commutant[r]`, §10.4) |
| `Commutant[r](p, q)` | the r-th commutant matrix of the spinor module of Spin(d), with `r` in `spin.commutant` (§10.4) |
| `TENSOR[...]` | any fixed spectator tensor declared with `tensor` |

Spinor reality (real, complex, quaternionic) and the Clifford normal form come from the general Clifford core (D8).
The model file declares only `Spin(d)` and the representations it uses.

## 6. Symmetries

```text
symmetry fermion_parity                               # the centre element that flips fermions
symmetry grading NAME signs=(X:+1, Pi:+1, psi:-1)     # a sign automorphism; or
symmetry gradings solve                               # solve for all of them over GF(2), as the old engine did
symmetry antiunitary NAME { X: -1 * delta(V), Pi: -1 * delta(V), psi: +1 * identity(S) }  # action per letter
symmetry charge_conjugation { X: -transpose, Pi: -transpose, psi: -transpose }
symmetry u1 NAME charges=(Z:+2, Zbar:-2, ...)
```

The check step certifies every declared symmetry against the Hamiltonian, the supercharges (as a set) and the gauge
generators, with a deliberately wrong version that must fail. It also runs the symmetry audit (DESIGN §5.3). The
plan step applies a symmetry when the state and the objective are invariant (DESIGN §5.4).

## 7. States

```text
state vacuum {
  gauge singlet                       # or: gauge spin 1, or gauge irrep (p, q)
  subgroup H = stabilizer(n)          # optional: a subgroup fixed by declared tensors; default the whole global group
  support singlet                     # H-singlet support (licenses one-sided global rows); or: invariant (density only)
  preserved Q                         # all supercharges; or: preserved Pminus Q (a projector on the supercharge index)
  energy zero                         # annihilated by H; or: eigen E (a scanned parameter); or: free
  charge M = 0                        # optional: U(1) sectors
}
```

The rows each declaration licenses are those of DESIGN §6.2. A declaration that licenses nothing extra adds no rows.

## 8. Parameters and scaling

- Parameters enter coefficients symbolically. Rows are built once and split by parameter monomial (DESIGN §3.6).
- `scaling` may declare an exact relation under which only a combination of parameters matters, for example a
  rescaling of letters that maps (c, μ) to (1, μ/c^(2/3)). Workflows then sweep the combination. The relation is
  checked, not trusted.

## 9. Examples

### 9.1 SU(2) BFSS (verified data from the old repository)

Source: `models/bfss_su2.py` at commit 08e1623. The old file declares the letters, weights, dagger signs,
brackets and terms below, and its tests verify the closure relation on all 136 supercharge pairs. This file copies
them in index notation, with SU(2) written directly as its SO(3) vector form (`A`) and `epshat = i eps`.

```text
model bfss_su2
group spin  : Spin(9) role=global
group gauge : SO(3)   role=gauge          # SU(2) adjoint as an SO(3) vector, as in the old engine
rep V = spin.vector
rep S = spin.spinor                       # real, 16 components
rep A = gauge.vector
letter X   : boson   real rep=(V, A) weight=2 dagger=+1
letter Pi  : boson   real rep=(V, A) weight=4 dagger=-1
letter psi : fermion real rep=(S, A) weight=3 dagger=+1
bracket X Pi = 1
bracket Pi X = -1
bracket psi psi = 1
operator Q[q: S] odd antihermitian =
    - Gamma[I](q, b) Pi[I, a] psi[b, a]
    + 1/2 GammaAS[I, J](q, b) epshat[a, c, e] X[I, a] X[J, c] psi[b, e]
operator H even hermitian =
    - 1/2 Pi[I, a] Pi[I, a]
    + 1/4 X[I, a] X[I, a] X[J, b] X[J, b]
    - 1/4 X[I, a] X[I, b] X[J, a] X[J, b]
    - 1/2 Gamma[I](p, q) epshat[a, b, c] psi[p, a] X[I, b] psi[q, c]
operator G[a: A] even hermitian =
    epshat[a, b, c] X[J, b] Pi[J, c]
    - 1/2 epshat[a, b, c] psi[g, b] psi[g, c]
hamiltonian H
supercharges Q
gauge_generators G
closure {Q[p], Q[q]} = -2 delta[p, q] H - 2 Gamma[K](p, q) X[K, a] G[a]
symmetry fermion_parity
symmetry gradings solve
observable x2 = 1/36 X[I, a] X[I, a]                  # <X.X>/(d N^2), d = 9, N = 2
observable p = 1/36 Pi[I, a] Pi[I, a]
observable kinetic_per_component = -1/72 Pi[I, a] Pi[I, a]
observable x4 = 1/1296 X[I, a] X[I, a] X[J, b] X[J, b]   # <(X.X)^2>/(2 d^2 N^3)
observable energy = H
state vacuum {
  gauge singlet
  support singlet
  preserved Q
  energy zero
}
```

The old repository also certified an antiunitary `K0` for this model (X and Pi change sign, psi does not), but never
attached it. Step 1 adds it as a declared symmetry, with its certificate (DESIGN §5.6).

### 9.2 Other models (format only; data and checks come at step 1)

- **SU(N) BFSS.** The same letters with `group gauge : SU(N)` and `rep A = gauge.adjoint`, with H and Q written in
  matrix notation (`Tr`, commutators). Charge conjugation is declared:
  `symmetry charge_conjugation { X: -transpose, Pi: -transpose, psi: -transpose }`. The coupling is chosen so that
  every coefficient is rational in the planner's basis, and it reproduces the old `bfss_sun` normalisation exactly.
- **Deformed BFSS.** The BFSS letters, a fixed vector `tensor n[I: V]`, the extra term `- n[I] X[I, a] G[a]` in
  the Hamiltonian, and a state with `gauge spin 1` and `preserved Pminus Q`, where `Pminus = (1 - Gamma(n))/2`.
- **D0–D4.** Adjoint letters as in BFSS, split by the declared global factors (Spin(5), SU(2), SU(2)); complex
  fundamental letters with `rep=(..., gauge.fundamental, flavour.antifundamental)`; a `flavour` group U(N_f); and
  gauge generators that include the fundamental bilinears.

## 10. Precise rules (added with the step 1 interfaces)

These settle what §2–§7 leave open, so the parser (`src/model/parse.h`) and the expansion (`src/model/expand.h`)
implement one reading.

### 10.1 Coefficients and constant terms

- A term is a coefficient followed by factors, or a coefficient alone: a constant term, such as a Weyl-ordering
  constant `- 3/4 mu` in a Hamiltonian.
- The coefficient is everything before the first factor: numbers, `i`, parameter names, `*`, `/`, `^` with an integer
  exponent, unary `-`, and parentheses, with sums allowed only inside parentheses. Juxtaposition multiplies:
  `1/2 i mu GammaAS[...]` has coefficient `i mu / 2`.
- Division is allowed only by a monomial: `1/N`, `c/3`, `mu^-1`, never `1/(c + mu)`.
- Parameters are real. Integer parameters (gauge ranks, dimensions) are bound by the settings before expansion, and may
  appear in coefficients (`1/N`).

### 10.2 Statements and names

- Statements may come in any order. Names are resolved after the whole file is read.
- `supercharges A, B, ...` may list several operators, such as `Q` and `Qdag`. The supercharges are all components of
  all the listed operators. The same holds for `gauge_generators`, `global_generators` and `flavour_generators`.
- Every name is distinct (§2): letters, tensors, operators, parameters, groups, representations, observables, states
  and index names.

### 10.3 Brackets and metrics

- `bracket A B = c` sets, for the components in the planner's basis (`src/tensor/basis.h`),

  $$[A_i, B_j\} = c\, g^{ij}$$

  with $g^{ij}$ the inverse of the contraction metric, taken slot by slot. For a complex letter, $B$ is in the conjugate
  representations and index $i$ pairs with index $i$.
- Both orders may be written (`bracket X Pi = 1`, `bracket Pi X = -1`). A missing order follows from graded
  antisymmetry, and a contradiction is an error. Letters with no bracket commute, or anticommute when both are fermions.
- For an SU(N) adjoint with the trace form $g_{AB} = \mathrm{Tr}(T_A T_B)$, `bracket X Pi = 1` is the old `bfss_sun`
  convention

  $$[X_{ij}, \Pi_{kl}] = \delta_{il}\delta_{jk} - \tfrac1N \delta_{ij}\delta_{kl}.$$

- Step 1 checks that the brackets agree with the dagger signs.

### 10.4 Spinors

- `spin.spinor` is the minimal real Clifford module of `Spin(d)`: 16 real components for $d = 9$, 8 for $d = 5$, 4 for
  $d = 3$ and 2 for $d = 2$, as in the old lower-supersymmetry builder. Spinor letters are real.
- `Gamma[I](p, q)` and `GammaAS[...](p, q)` are the module's real symmetric matrices and their antisymmetrised
  products. Two spinor indices contract with $\delta$.
- `spinor+` and `spinor-` are the halves under the orientation $\Gamma^1 \cdots \Gamma^d$. They exist as real
  representations only when $d$ is a multiple of 4.
- Complex and quaternionic structures are the commutant of the module. The symmetry audit (DESIGN §5.3) finds them as
  extra continuous symmetries, and the model file then declares them.

### 10.5 Fixed tensors

- `tensor NAME[i: R, j: R2] = { [1, 1]: 1, [2, 2]: 1, [3, 3]: 1 }` lists the nonzero components, with 1-based indices
  in the planner's basis of each slot (the standard basis for vectors). Unlisted components are zero.
- `tensor NAME[...] = EXPRESSION` defines a tensor in closed form from other tensors, for example

  ```text
  tensor Pminus[p: S, q: S] = 1/2 delta[p, q] - 1/2 n[I] Gamma[I](p, q)
  ```

- Tensors with spinor or adjoint slots are written in closed form only, since their components depend on the basis.

### 10.6 Symmetry actions

```text
symmetry antiunitary NAME { LETTER: COEFFICIENT [* MAP(REP)]..., ... }
symmetry charge_conjugation { LETTER: COEFFICIENT * transpose, ... }
```

- `MAP` is `identity` (or `delta`), or a declared or primitive tensor with two indices acting on that slot as a matrix,
  index order [new, old]. Slots without a map are left alone, and unlisted letters are fixed.
- `transpose` acts on an adjoint letter in matrix notation, $X \mapsto X^T$: in the basis of `src/tensor/basis.h` it is
  the sign each basis matrix takes under transposition.
- An antiunitary also conjugates every coefficient. The action on a complex letter's conjugate follows from the dagger.

### 10.7 Matrix notation

- `Tr(A[...] B[...] ...)` is the trace, over the gauge group's defining representation, of the product of the letters'
  matrices $L = \sum_A L_A T_A$ ($T_A$ from the adjoint basis). Each letter carries its other indices in brackets. The
  entries multiply as operators, in the written order.
- `[P, Q]` inside a trace is the matrix commutator $PQ - QP$, with operator entries in the written order.
- `Dual[a]`, inside a trace or a line, is the dual basis matrix $g^{ab} T_b$ of the gauge adjoint, with its adjoint
  index `a`, so that `Tr(C Dual[a])` gives the contravariant components of a matrix $C = C^a T_a$ (§10.9).
- An open line is written `Line(Phibar[...] X[...] ... Phi[...])`. Its first and last factors are fundamental or
  antifundamental letters, and the gauge indices contract along the line.

### 10.8 Global factors broken by fixed tensors

When fixed tensors break a declared global factor, as `n` breaks the `Spin(9)` of the deformed BFSS model to Spin(8),
step 1 certifies the subalgebra that preserves H, the span of the supercharges and the span of the gauge generators. It
computes this exactly and reports its dimension. The state's `subgroup` declaration (§7) is used from step 2 on.

### 10.9 Operator references

An operator of the model may appear as a factor, with its open indices: `H`, `G[a]`, `Q[p]`. It stands for its
expansion. Closure right sides use this, as in `{Q[p], Q[q]} = -2 delta[p, q] H - 2 Gamma[K](p, q) X[K, a] G[a]`. A
repeated adjoint index contracts with the trace form, so the components of an adjoint operator are contravariant
($G = G^a T_a$); `Dual[a]` (§10.7) produces exactly such components:
`operator G[a: A] even hermitian = Tr([X[J], Pi[J]] Dual[a]) - 1/2 Tr(psi[r] psi[r] Dual[a])`.

### 10.10 Generators and how they are certified

`gauge_generators`, `global_generators` and `flavour_generators` name operators (with one open index over the generator
basis). Step 1 certifies each by commutators in the Weyl algebra: $[J, H] = 0$, $[J, Q_p]$ in the span of the
supercharges, $[J, G_a]$ in the span of the gauge generators. Each certified generator counts in the declared dimension
of the symmetry audit. This is how symmetries that no representation carries are declared, for example the R-symmetry
of the reduced spinor models, written with `Commutant`:

```text
rep C = spin.commutant
operator R[r: C] even hermitian = -1/4 i Commutant[r](a, b) psi[a, x] psi[b, x]
global_generators R
```

### 10.11 States at general N

A state's gauge clause names the representation: `gauge singlet`, `gauge adjoint` (spin 1 at SU(2)), or `gauge irrep
(p, q)`. State clauses are read from step 4 on.

### 10.12 The symmetries the old engine used

`--symmetries old` (`docs/FILE_FORMATS.md` §6) applies exactly the symmetries the old engine applied to the model, so
that exact counts can be compared with the reference. Engine code cannot name models, so the model file marks them:
a symmetry statement followed by the word `old` was applied by the old engine, for example

```text
symmetry antiunitary K0 old { X: -1, Pi: -1 }
```

Fermion parity and Hermiticity are always applied. `--symmetries all` applies every declared and certified symmetry
(DESIGN §5.4). Each file's comments say where in the old code each `old` symmetry was applied (for example, a reality
rule that amounts to an antiunitary).

### 10.13 Small rules settled with the parser and the model files

- **Distinct names.** Letters, tensors, operators, parameters, groups, representations, observables and states have
  distinct names. An index name may not equal a letter, tensor, operator or parameter name (§2); it may equal an
  observable's name (the example of §9.1 uses `p` for both). A `u1` symmetry may share its name with the operator that
  generates it (`symmetry u1 M` and `operator M`).
- **Signs at the end of a line.** A `+` or `-` glued to a word, as in `rep S = spin.spinor-`, ends the statement; only a
  free-standing `+` or `-` continues it (§2).
- **Bare letters in matrix notation.** Inside `Tr(...)` and `Line(...)`, a letter with no slot besides its gauge slot is
  written without brackets: `Tr(Z Zbar)`.

### 10.14 Index positions for metrics other than δ

Settled with the expansion task. Letters, operators, group generators and `Dual[a]` carry upper indices; primitive and
declared tensors carry lower ones. A repeated index contracts an upper with an upper index through the metric $g$, an
upper with a lower index directly, and a lower with a lower index through $g^{-1}$. Open indices are upper for
operators and lower for tensors. On an open line, an antifundamental first letter or a fundamental last letter pairs
directly; otherwise the letter's own metric is used. For representations whose metric is δ, all of this is plain index
matching.
