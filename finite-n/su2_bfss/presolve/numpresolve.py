#!/usr/bin/env python3
"""numpresolve.py: a NUMERICAL presolve of an SDP in SDPA sparse format (2026-11-27).

The problem is  X_b(w) = sum_j F_bj w_j - F_b0 >= 0  for every block b, minimise c . w  (the engine's `frexport`
files: problem_exact.dat-s with the objective as one variable, objective_constant.txt beside it).

It repeats, to a fixed point, the reductions of the engine's exact presolve (mqm_bootstrap steps/solve/solve_step.cpp),
which were enough at SU(2) L12-L15, but decides them numerically, so that they also work on data whose solved map was
rounded (zeros are then only zero to the digits written):

  1. common kernel of a block (v with F_bj v = 0 for every j, the constant included): the block is cut down to a
     principal submatrix (no arithmetic on the data);
  2. lineality: a combination a of variables with sum_j a_j F_bj = 0 in every block; with c . a = 0 one variable of it
     is fixed to 0, otherwise the problem is unbounded where feasible (reported, nothing is written);
  3. recession variable: a variable j with c_j = 0 whose matrices are all positive (or all negative) semidefinite:
     every block is restricted to ker F_bj (kernel basis [X; I], so most rows are untouched) and w_j is removed.
     Tried from the last variable down, one at a time, as the engine does.

Recession directions that mix several variables (the engine's probe SDP) are NOT searched: the summary says whether
any single-variable candidate was left undecided and gives the last random-rank deficit, so the caller can tell.

Every decision is a gap test: a quantity relative to its natural scale is "zero" below --zero (default 1e-190) and
"nonzero" above --nonzero (default 1e-120); anything in between stops the run with a message naming the block and the
value. The largest zero and the smallest nonzero met are reported per kind of decision.

Arithmetic: gmpy2 mpfr at --bits (default 1100) in numpy object arrays, float64 only to screen (eigenvalues, Gram
matrix) and never to accept. Blocks are spread over --procs worker processes (contiguous ranges, balanced by k^3).

usage: numpresolve.py IN.dat-s OUTDIR [--objective FILE] [--procs N] [--bits B] [--digits D] [--zero Z] [--nonzero NZ]
writes OUTDIR/min/problem_exact.dat-s, OUTDIR/max/problem_exact.dat-s (c negated), objective_constant.txt in each,
OUTDIR/presolve.log, presolve.json, vars.map, blocks.map.
"""
import argparse
import json
import math
import multiprocessing as mp
import os
import random
import shutil
import sys
import time
import traceback

import gmpy2
import numpy as np
from gmpy2 import mpfr

NEG = -1.0e18  # log2 of zero


class Ambiguous(Exception):
    pass


def set_bits(bits):
    gmpy2.get_context().precision = bits


def shift(x, e):
    """x * 2^e, exact."""
    return gmpy2.mul_2exp(x, e) if e >= 0 else gmpy2.div_2exp(x, -e)


def lg2(A):
    """log2 |a| per entry of an object array (NEG for zero); floats where they do not underflow."""
    f = np.abs(A.astype(np.float64))
    out = np.full(f.shape, NEG)
    nz = f > 0
    out[nz] = np.log2(f[nz])
    under = (~nz) & (A != 0)  # nonzero but below the float range
    if under.any():
        for idx in np.argwhere(under):
            out[tuple(idx)] = float(gmpy2.get_exp(mpfr(A[tuple(idx)])))
    return out


def lg2_scalar(x):
    if x == 0:
        return NEG
    f = abs(float(x))
    return math.log2(f) if f > 0 else float(gmpy2.get_exp(mpfr(x)))


def scale_sym(A, e):
    """A[i, c] * 2^-(e_i + e_c), exact (a copy)."""
    k = A.shape[0]
    B = np.empty_like(A)
    for i in range(k):
        for c in range(k):
            x = A[i, c]
            B[i, c] = shift(x, -(e[i] + e[c])) if x != 0 else x
    return B


class Gap:
    """The margins of one kind of decision: the largest zero and the smallest nonzero, as log10."""

    def __init__(self):
        self.zero = -1e9
        self.nonzero = 1e9
        self.n = 0

    def add(self, zero=None, nonzero=None):
        self.n += 1
        if zero is not None and zero > self.zero:
            self.zero = zero
        if nonzero is not None and nonzero < self.nonzero:
            self.nonzero = nonzero

    def merge(self, o):
        self.n += o.n
        self.zero = max(self.zero, o.zero)
        self.nonzero = min(self.nonzero, o.nonzero)

    def text(self):
        z = "none" if self.zero < -1e8 else "1e%.0f" % self.zero
        nz = "none" if self.nonzero > 1e8 else "1e%.0f" % self.nonzero
        return "largest zero %s, smallest nonzero %s (%d decisions)" % (z, nz, self.n)


L10 = math.log10(2.0)


class Tests:
    """Gap tests on log2 ratios."""

    def __init__(self, zero, nonzero):
        self.lz = math.log2(zero)
        self.lnz = math.log2(nonzero)
        self.gaps = {}

    def gap(self, kind):
        return self.gaps.setdefault(kind, Gap())

    def is_zero(self, kind, l, what):
        """l: log2 of a ratio. True: zero; False: nonzero; in between: Ambiguous."""
        if l <= self.lz:
            self.gap(kind).add(zero=l * L10 if l > NEG / 2 else None)
            return True
        if l >= self.lnz:
            self.gap(kind).add(nonzero=l * L10)
            return False
        raise Ambiguous("%s: %s has relative size 1e%.1f, between the zero cut 1e%.0f and the nonzero cut 1e%.0f" %
                        (kind, what, l * L10, self.lz * L10, self.lnz * L10))


def gauss_full(A, T, kind, what, l0=None):
    """Gaussian elimination with complete pivoting on a copy of A (n x m object array). Returns
    (rank, row permutation, column permutation, U) with U the eliminated array in permuted order (its first `rank`
    rows upper trapezoidal). Pivots are judged relative to 2^l0 (default: the first pivot)."""
    A = A.copy()
    n, m = A.shape
    rp = list(range(n))
    cp = list(range(m))
    rank = 0
    for t in range(min(n, m)):
        f = np.abs(A[t:, t:].astype(np.float64))
        idx = int(np.argmax(f))
        i, c = divmod(idx, m - t)
        if f[i, c] == 0.0:  # zero or below the float range: the exact logs
            l = lg2(A[t:, t:])
            idx = int(np.argmax(l))
            i, c = divmod(idx, m - t)
            lp = l[i, c]
        else:
            lp = math.log2(f[i, c])
        if lp <= NEG / 2:
            break
        if l0 is None:
            l0 = lp
        if T.is_zero(kind, lp - l0, what + " (pivot %d of %d x %d)" % (t + 1, n, m)):
            break
        i += t
        c += t
        if i != t:
            A[[t, i], :] = A[[i, t], :]
            rp[t], rp[i] = rp[i], rp[t]
        if c != t:
            A[:, [t, c]] = A[:, [c, t]]
            cp[t], cp[c] = cp[c], cp[t]
        rank += 1
        if t + 1 < n:
            p = A[t, t]
            col = A[t + 1:, t] / p
            nzr = np.nonzero(col != 0)[0]
            if nzr.size and t + 1 < m:
                row = A[t, t + 1:]
                nzc = np.nonzero(row != 0)[0]
                if nzc.size:
                    A[np.ix_(t + 1 + nzr, t + 1 + nzc)] -= np.outer(col[nzr], row[nzc])
            A[t + 1:, t] = mpfr(0)
    return rank, rp, cp, A


def null_from_u(U, rank, cp):
    """The null space of the eliminated array (first `rank` rows upper trapezoidal, columns permuted by cp):
    an m x (m - rank) object array N with U_orig N = 0, its rows in the ORIGINAL column order, identity on the free
    columns."""
    m = U.shape[1]
    nf = m - rank
    X = np.empty((rank, nf), dtype=object)
    for i in range(rank - 1, -1, -1):
        acc = -U[i, rank:]
        if i + 1 < rank:
            row = U[i, i + 1:rank]
            nz = np.nonzero(row != 0)[0]
            if nz.size:
                acc = acc - row[nz].dot(X[i + 1 + nz, :])
        X[i, :] = acc / U[i, i]
    N = np.empty((m, nf), dtype=object)
    N[:, :] = mpfr(0)
    for i in range(rank):
        N[cp[i], :] = X[i, :]
    for q in range(nf):
        N[cp[rank + q], q] = mpfr(1)
    return N


def ldl_psd(E, T, kind, what):
    """A symmetric object array E scaled so that its largest entry is about 1: positive semidefinite?
    LDL^T with diagonal pivoting. Returns (ok, rank, perm, L) with L (k x rank) unit lower trapezoidal in permuted
    order; ok False: indefinite (decided by a clearly negative diagonal or a clearly nonzero entry beside a zero
    diagonal)."""
    A = E.copy()
    k = A.shape[0]
    perm = list(range(k))
    L = np.empty((k, 0), dtype=object)
    cols = []
    rank = 0
    for t in range(k):
        dg = np.array([float(A[i, i]) for i in range(t, k)])
        i = int(np.argmax(dg))
        dmax = dg[i]
        dmin = float(dg.min())
        if dmin < 0 and not T.is_zero(kind, lg2_scalar(dmin), what + " (a negative diagonal of the remainder)"):
            return False, rank, perm, None
        if dmax <= 0 or T.is_zero(kind, lg2_scalar(A[t + i, t + i]), what + " (pivot %d of %d)" % (t + 1, k)):
            rem = lg2(A[t:, t:])
            lmax = float(rem.max())
            if lmax > NEG / 2 and not T.is_zero(kind, lmax, what + " (the remainder beside a zero diagonal)"):
                return False, rank, perm, None
            break
        i += t
        if i != t:
            A[[t, i], :] = A[[i, t], :]
            A[:, [t, i]] = A[:, [i, t]]
            perm[t], perm[i] = perm[i], perm[t]
            for cl in cols:
                cl[t], cl[i] = cl[i], cl[t]
        p = A[t, t]
        col = np.empty(k, dtype=object)
        col[:] = mpfr(0)
        col[t] = mpfr(1)
        if t + 1 < k:
            l = A[t + 1:, t] / p
            col[t + 1:] = l
            nz = np.nonzero(l != 0)[0]
            if nz.size:
                A[np.ix_(t + 1 + nz, t + 1 + nz)] -= np.outer(l[nz], A[t + 1 + nz, t])
            A[t + 1:, t] = mpfr(0)
            A[t, t + 1:] = mpfr(0)
        cols.append(col)
        rank += 1
    if cols:
        L = np.stack(cols, axis=1)
    return True, rank, perm, L


class Worker:
    """The blocks lo..hi-1. Per block: k, M[j] (k x k object arrays, symmetric, full), NZ[j] (their nonzero masks),
    F[j] (float64 images, screening only), ref0 (per row: log2 of its largest entry over the normalised matrices AS
    READ: the scale against which later entries are noise or not), rl / e (the current row scales and the scaling
    exponents taken from them), rows (the input rows a row stands for), dirty, deficit."""

    def __init__(self, wid, args, sizes, lo, hi):
        self.wid = wid
        self.a = args
        set_bits(args.bits)
        self.T = Tests(args.zero, args.nonzero)
        self.Z = mpfr(0)
        self.blk = {}
        for b in range(lo, hi):
            k = abs(sizes[b - 1])
            self.blk[b] = dict(k=k, rows=list(range(1, k + 1)), M={}, F={}, NZ={}, dirty=True, deficit=0, scr={}, k0=k, mixed=False)
        self.norm = None
        self.dropped_entries = 0
        self.pending = {}

    # ---- loading
    def load(self, lines):
        Z = self.Z
        blk = self.blk
        for line in lines:
            a = line.split()
            if len(a) < 5:
                continue
            v = mpfr(a[4])
            if v == 0:
                continue
            j = int(a[0])
            B = blk[int(a[1])]
            r = int(a[2]) - 1
            c = int(a[3]) - 1
            M = B["M"].get(j)
            if M is None:
                M = np.empty((B["k"], B["k"]), dtype=object)
                M[:, :] = Z
                B["M"][j] = M
            M[r, c] = v
            M[c, r] = v
        return None

    def sumsq(self):
        out = {}
        for B in self.blk.values():
            for j, M in B["M"].items():
                f = M.astype(np.float64)
                out[j] = out.get(j, 0.0) + float((f * f).sum())
        return out

    def set_norms(self, norm):
        self.norm = norm
        self.ne = {j: int(round(math.log2(n))) if n > 0 else 0 for j, n in norm.items()}
        for b in self.blk:
            self.clean(b)
        return self.stats()

    def clean(self, b):
        """Entries at the zero cut, relative to sqrt(row scale x column scale) AS READ and the variable's norm, become
        exact zeros; a matrix left without entries is removed. Masks, float images and current scales refreshed."""
        B = self.blk[b]
        T = self.T
        k = B["k"]
        if k == 0:
            B["M"], B["F"], B["NZ"] = {}, {}, {}
            B["rl"] = np.zeros(0)
            B["e"] = []
            B["ref0"] = np.zeros(0)
            return
        logs = {j: lg2(M) for j, M in B["M"].items()}
        if "ref0" not in B:
            ref0 = np.full(k, NEG)
            for j, l in logs.items():
                ref0 = np.maximum(ref0, l.max(axis=1) - self.ne[j])
            B["ref0"] = ref0
        ref0 = np.where(B["ref0"] > NEG / 2, B["ref0"], 0.0)
        pair = 0.5 * (ref0[:, None] + ref0[None, :])
        rl = np.full(k, NEG)
        for j in list(B["M"].keys()):
            M = B["M"][j]
            l = logs[j]
            nz = l > NEG / 2
            rel = l - pair - self.ne[j]
            kill = nz & (rel <= T.lz)
            amb = nz & (rel > T.lz) & (rel < T.lnz)
            if amb.any():
                i, c = np.argwhere(amb)[0]
                raise Ambiguous("cleanup: block %d variable %d entry (%d, %d) has relative size 1e%.1f, between the zero cut and the nonzero cut" %
                                (b, j, i + 1, c + 1, rel[i, c] * L10))
            if kill.any():
                T.gap("cleanup").add(zero=float(rel[kill].max()) * L10)
                M[kill] = self.Z
                self.dropped_entries += int(kill.sum())
                l[kill] = NEG
                nz = nz & ~kill
            if nz.any():
                T.gap("cleanup").add(nonzero=float(rel[nz].min()) * L10)
                M[~nz] = self.Z  # one shared zero
                B["NZ"][j] = nz
                B["F"][j] = M.astype(np.float64)
                rl = np.maximum(rl, l.max(axis=1) - self.ne[j])
            else:
                del B["M"][j]
                B["F"].pop(j, None)
                B["NZ"].pop(j, None)
        for j in [j for j in B["F"] if j not in B["M"]]:
            del B["F"][j]
            B["NZ"].pop(j, None)
        B["rl"] = rl
        B["e"] = [int(math.floor(x / 2.0 + 0.5)) if x > NEG / 2 else 0 for x in rl]

    def stats(self):
        rows = sum(B["k"] for B in self.blk.values())
        live = sum(1 for B in self.blk.values() if B["k"] > 0)
        nnz = 0
        used = {}
        for B in self.blk.values():
            if B["k"] == 0:
                continue
            for j, z in B["NZ"].items():
                nnz += int(np.count_nonzero(np.triu(z)))
                used[j] = used.get(j, 0) + 1
        return dict(rows=rows, blocks=live, nnz=nnz, used=used, deficit=sum(B["deficit"] for B in self.blk.values()),
                    deficit_blocks=[(b, B["deficit"], B["k"]) for b, B in self.blk.items() if B["deficit"]])

    def restrict(self, b, keep):
        """The principal submatrix on the rows `keep`: no arithmetic."""
        B = self.blk[b]
        ix = np.ix_(keep, keep)
        for j in list(B["M"].keys()):
            B["M"][j] = B["M"][j][ix].copy()
        B["ref0"] = B["ref0"][keep]
        B["rows"] = [B["rows"][i] for i in keep]
        B["k"] = len(keep)
        B["dirty"] = True
        B["scr"] = {}
        self.clean(b)

    # ---- 1. common kernels
    def kernels(self, seed):
        out = []
        T = self.T
        for b, B in self.blk.items():
            if not B["dirty"]:
                continue
            B["dirty"] = False
            B["deficit"] = 0
            k = B["k"]
            if k == 0:
                continue
            t0 = time.time()
            ndead = 0
            dead = [i for i in range(k) if B["rl"][i] <= NEG / 2]
            if dead:  # rows without any entry: common kernel rows as they stand
                ndead = len(dead)
                self.restrict(b, [i for i in range(k) if B["rl"][i] > NEG / 2])
                B["dirty"] = False
                k = B["k"]
                if k == 0:
                    out.append((b, ndead, 0, time.time() - t0))
                    continue
            J = sorted(B["M"].keys())
            rng = random.Random(seed * 1000003 + b)
            e = B["e"]
            R = np.empty((k, k), dtype=object)
            R[:, :] = self.Z
            for j in J:
                z = B["NZ"][j]
                r = shift(mpfr(rng.choice((-1, 1)) * (0.5 + rng.random())), -self.ne[j])
                R[z] = R[z] + r * B["M"][j][z]
            Rs = scale_sym(R, e)
            rank, rp, cp, U = gauss_full(Rs, T, "kernel rank", "block %d: the pencil at a random point" % b)
            if rank == k:
                if ndead:
                    out.append((b, ndead, 0, time.time() - t0))
                continue
            n0 = k - rank
            Ns = null_from_u(U, rank, cp)  # scaled coordinates, k x n0
            for q in range(n0):  # each null vector to largest entry about 1
                sh = -int(round(float(lg2(Ns[:, q]).max())))
                for i in range(k):
                    if Ns[i, q] != 0:
                        Ns[i, q] = shift(Ns[i, q], sh)
            N = np.empty_like(Ns)  # the block's coordinates: v = S v'
            for i in range(k):
                for q in range(n0):
                    N[i, q] = shift(Ns[i, q], -e[i]) if Ns[i, q] != 0 else Ns[i, q]
            # which combinations of them EVERY matrix kills: S F_j N / n_j, stacked over j
            stack = []
            for j in J:
                z = B["NZ"][j]
                cols = np.nonzero(z.any(axis=0))[0]
                rows = np.nonzero(z.any(axis=1))[0]
                Tj = B["M"][j][np.ix_(rows, cols)].dot(N[cols, :])
                for a_, i in enumerate(rows):
                    for q in range(n0):
                        if Tj[a_, q] != 0:
                            Tj[a_, q] = shift(Tj[a_, q], -e[i] - self.ne[j])
                stack.append(Tj)
            St = np.concatenate(stack, axis=0)
            lmax = float(lg2(St).max())
            what = "block %d: the matrices on the %d null vectors of the random point" % (b, n0)
            if lmax <= NEG / 2 or T.is_zero("common kernel", lmax, what):
                Vs = Ns
            else:
                r1, rp1, cp1, U1 = gauss_full(St, T, "common kernel", what, l0=0.0)
                if r1 == n0:
                    B["deficit"] = n0
                    out.append((b, ndead, n0, time.time() - t0))
                    continue
                Vs = Ns.dot(null_from_u(U1, r1, cp1))
            n1 = Vs.shape[1]
            B["deficit"] = n0 - n1
            # the rows dropped: where the kernel vectors are largest (complete pivoting on the scaled vectors)
            r2, rp2, cp2, U2 = gauss_full(Vs, T, "kernel rows", "block %d: its %d kernel vectors" % (b, n1))
            if r2 != n1:
                raise Ambiguous("block %d: %d kernel vectors of rank %d" % (b, n1, r2))
            drop = set(rp2[:n1])
            deficit = B["deficit"]
            self.restrict(b, [i for i in range(k) if i not in drop])
            B["deficit"] = deficit
            out.append((b, ndead + n1, n0 - n1, time.time() - t0))
        return out

    # ---- 2. lineality
    def gram(self, vars_):
        m = len(vars_)
        at = {j: i for i, j in enumerate(vars_)}
        G = np.zeros((m, m))
        for B in self.blk.values():
            js = [j for j in B["F"] if j in at]
            if not js or B["k"] == 0:
                continue
            Mt = np.stack([B["F"][j].ravel() / self.norm[j] for j in js])
            G[np.ix_([at[j] for j in js], [at[j] for j in js])] += Mt.dot(Mt.T)
        return G

    def sample(self, vars_, per):
        """Positions (block, r, c) where some variable is large, with every variable's scaled value there."""
        out = []
        seen = set()
        for b, B in self.blk.items():
            k = B["k"]
            if k == 0:
                continue
            e = B["e"]
            for j in vars_:
                f = B["F"].get(j)
                if f is None:
                    continue
                a = np.abs(np.triu(f))
                for o in np.argsort(a.ravel())[::-1][:per]:
                    r, c = divmod(int(o), k)
                    if a[r, c] == 0 or (b, r, c) in seen:
                        continue
                    seen.add((b, r, c))
                    col = []
                    for i in vars_:
                        M = B["M"].get(i)
                        x = M[r, c] if M is not None else self.Z
                        col.append(shift(x, -e[r] - e[c] - self.ne[i]) if x != 0 else self.Z)
                    out.append(((b, r, c), col))
        return out

    def residual(self, vars_, a):
        """max over my blocks of |sum_i a_i F_i / n_i| in scaled coordinates, as log2, with where."""
        best = (NEG, None)
        for b, B in self.blk.items():
            k = B["k"]
            if k == 0:
                continue
            S = None
            for i, j in enumerate(vars_):
                M = B["M"].get(j)
                if M is None or a[i] == 0:
                    continue
                t = shift(a[i], -self.ne[j]) * M
                S = t if S is None else S + t
            if S is None:
                continue
            l = lg2(S) - 0.5 * (B["rl"][:, None] + B["rl"][None, :])
            r, c = divmod(int(np.argmax(l)), k)
            if l[r, c] > best[0]:
                best = (float(l[r, c]), (b, r, c))
        return best

    def drop_variable(self, j):
        for b, B in self.blk.items():
            if j in B["M"]:
                del B["M"][j]
                B["dirty"] = True
                B["scr"] = {}
                self.clean(b)
        return None

    # ---- 3. recession variables
    def screen(self, cands):
        """Per candidate: +1 / -1 (every block of mine that has it is semidefinite of that sign, by float64),
        0 (rejected), None (none of my blocks has it)."""
        out = {}
        for j in cands:
            common = None
            for b, B in self.blk.items():
                f = B["F"].get(j)
                if f is None or B["k"] == 0:
                    continue
                s = B["scr"].get(j)
                if s is None:
                    s = self.screen_one(f)
                    B["scr"][j] = s
                if s == 0 or (common is not None and s != common):
                    common = 0
                    break
                common = s
            out[j] = common
        return out

    @staticmethod
    def screen_one(f):
        """The engine's screen: diagonal signs, then float64 eigenvalues with a tolerance of 1e-9."""
        big = float(np.abs(f).max())
        d = np.diag(f)
        sig = d[np.abs(d) > 1e-12 * big]
        if sig.size and (sig > 0).any() and (sig < 0).any():
            return 0
        w = np.linalg.eigvalsh(f)
        lmin, lmax = min(0.0, float(w[0])), max(0.0, float(w[-1]))
        tol = 1e-9 * max(-lmin, lmax)
        return 1 if lmin >= -tol else (-1 if lmax <= tol else 0)

    def confirm(self, dn):
        """dn: {variable: coefficient} in normalised coordinates (B_b = sum_j dn_j F_bj / 2^ne_j). Every block of mine
        where B_b is not zero: positive semidefinite, in high precision. The factorisations are kept for project()."""
        T = self.T
        self.pending = {}
        ranks = 0
        name = "variable %d" % list(dn)[0] if len(dn) == 1 else "the direction"
        for b, B in self.blk.items():
            k = B["k"]
            js = [j for j in dn if j in B["M"]]
            if not js or k == 0:
                continue
            if len(js) == 1:
                E = B["M"][js[0]] * shift(dn[js[0]], -self.ne[js[0]])
            else:
                E = np.empty((k, k), dtype=object)
                E[:, :] = self.Z
                for j in js:
                    z = B["NZ"][j]
                    E[z] = E[z] + shift(dn[j], -self.ne[j]) * B["M"][j][z]
            E = scale_sym(E, B["e"])
            lmax = float(lg2(E).max())
            if lmax <= NEG / 2 or (len(dn) > 1 and T.is_zero("direction block", lmax, "block %d: %s there" % (b, name))):
                continue  # the direction is zero in this block
            sh = -int(round(lmax))
            for i in range(k):
                for c in range(k):
                    if E[i, c] != 0:
                        E[i, c] = shift(E[i, c], sh)
            ok, rank, perm, L = ldl_psd(E, T, "recession", "block %d, %s" % (b, name))
            if not ok:
                if len(dn) == 1:
                    B["scr"][js[0]] = 0
                self.pending = {}
                return (False, b, 0)
            self.pending[b] = (rank, perm, L)
            ranks += rank
        return (True, None, ranks)

    def project(self):
        """Every block where the confirmed direction is not zero restricted to its kernel there (basis [X; I] on the
        rows the factorisation did not pivot on). The caller then removes one variable of the direction."""
        removed = 0
        times = []
        for b, (rank, perm, L) in self.pending.items():
            B = self.blk[b]
            k = B["k"]
            t0 = time.time()
            if rank == 0:
                continue
            e = B["e"]
            P = perm[:rank]
            C = perm[rank:]
            nC = k - rank
            removed += rank
            if nC == 0:
                B["k"] = 0
                B["rows"] = []
                B["dirty"] = True
                B["scr"] = {}
                self.clean(b)
                continue
            # scaled kernel [X'; I]: L11^T X' = -L21^T (L11 unit lower, entries at most 1 in size)
            L11 = L[:rank, :]
            L21 = L[rank:, :]
            Xs = np.empty((rank, nC), dtype=object)
            for i in range(rank - 1, -1, -1):
                acc = -L21[:, i]
                if i + 1 < rank:
                    col = L11[i + 1:, i]
                    nz = np.nonzero(col != 0)[0]
                    if nz.size:
                        acc = acc - col[nz].dot(Xs[i + 1 + nz, :])
                Xs[i, :] = acc
            # the block's coordinates, identity on the rows C (ascending): X[a, q] = 2^(-e_P[a] + e_C[q]) X'[a, q]
            order = sorted(range(nC), key=lambda q: C[q])
            Cs = [C[q] for q in order]
            X = np.empty((rank, nC), dtype=object)
            for a_ in range(rank):
                for q_, q in enumerate(order):
                    x = Xs[a_, q]
                    X[a_, q_] = shift(x, -e[P[a_]] + e[C[q]]) if x != 0 else x
            cq = np.nonzero((X != 0).any(axis=0))[0]  # the rows of C the kernel basis touches
            Xc = X[:, cq]
            ixCC = np.ix_(Cs, Cs)
            ixPC = np.ix_(P, Cs)
            ixPP = np.ix_(P, P)
            for i in list(B["M"].keys()):
                M = B["M"][i]
                z = B["NZ"][i]
                FCC = M[ixCC].copy()
                if cq.size and z[P, :].any():
                    # F' = F_CC + X^T Y + (F_PC)^T X,  Y = F_PC + F_PP X; X has columns on cq only, so only the rows
                    # and columns cq change: the rows are computed, the columns mirrored (the other entries stay the
                    # same objects: no new numbers, no memory)
                    FPC = M[ixPC]
                    Y = FPC.copy()
                    if z[ixPP].any():
                        Y[:, cq] = Y[:, cq] + M[ixPP].dot(Xc)
                    Rw = FCC[cq, :] + Xc.T.dot(Y)
                    if z[ixPC].any():
                        Rw[:, cq] = Rw[:, cq] + FPC[:, cq].T.dot(Xc)
                    Sq = Rw[:, cq]
                    Rw[:, cq] = (Sq + Sq.T) / 2
                    FCC[cq, :] = Rw
                    FCC[:, cq] = Rw.T
                B["M"][i] = FCC
            B["ref0"] = B["ref0"][Cs]
            B["rows"] = [B["rows"][i] for i in Cs]
            B["k"] = nC
            B["dirty"] = True
            B["scr"] = {}
            B["mixed"] = True
            self.clean(b)
            times.append((time.time() - t0, b, rank, k))
        self.pending = {}
        return removed, sorted(times, reverse=True)[:3]

    # ---- 4. recession directions of several variables: the engine's conditions and probe SDP
    def probe_start(self):
        for B in self.blk.values():
            B["plive"] = np.ones(B["k"], dtype=bool)
        self.probe = {}
        return None

    def conditions(self, vars_, Bs, y=None, tol=0.0):
        """Bs (len(vars_) x s, object): a basis of the subspace of directions in normalised coordinates. A row of a
        block whose diagonal vanishes for every direction of the subspace vanishes in any positive semidefinite
        B_b(d): its entries are linear conditions. With y (float64 coordinates of the probe's solution, which lies in
        the relative interior of its face): also a row whose diagonal vanishes AT y, by float64 with tolerance tol --
        it vanishes on the whole face (the engine's face step; a float decision, so its two margins are returned).
        Returns (rows newly found, the conditions reduced to independent rows over the s coordinates or None,
        (largest ratio taken as zero, smallest ratio taken as nonzero) of the float decisions)."""
        T = self.T
        s = Bs.shape[1]
        at = {j: i for i, j in enumerate(vars_)}
        found = 0
        basis = None
        fz, fnz = 0.0, float("inf")
        yf = None if y is None else np.asarray(y, dtype=np.float64)
        for b, B in self.blk.items():
            k = B["k"]
            js = [j for j in vars_ if j in B["M"]]
            if k == 0 or not js:
                continue
            e = B["e"]
            live = B["plive"]
            if not live.any():
                continue
            Bj = Bs[[at[j] for j in js], :]
            dg = np.empty((len(js), k), dtype=object)
            for a_, j in enumerate(js):
                M = B["M"][j]
                for i in range(k):
                    x = M[i, i]
                    dg[a_, i] = shift(x, -2 * e[i] - self.ne[j]) if x != 0 else x
            Dg = dg.T.dot(Bj)  # k x s
            l = lg2(Dg).max(axis=1)
            new = []
            if yf is not None:
                Df = Dg.astype(np.float64)
                val = np.abs(Df.dot(yf))
                ref = np.abs(Df).max(axis=1) * float(np.abs(yf).max())
            for i in np.nonzero(live)[0]:
                if l[i] <= NEG / 2 or T.is_zero("probe diagonal", float(l[i]), "block %d row %d: its diagonal over the subspace" % (b, i + 1)):
                    new.append(int(i))
                elif yf is not None and ref[i] > 0:
                    r = float(val[i] / ref[i])
                    if r <= tol:
                        new.append(int(i))
                        fz = max(fz, r)
                    else:
                        fnz = min(fnz, r)
            if not new:
                continue
            found += len(new)
            rows = [] if basis is None else [basis]
            anyz = np.zeros((k, k), dtype=bool)
            for j in js:
                anyz |= B["NZ"][j]
            for i in new:
                cols = np.nonzero(anyz[i])[0]
                live[i] = False
                if cols.size == 0:
                    continue
                rm = np.empty((len(js), cols.size), dtype=object)
                for a_, j in enumerate(js):
                    M = B["M"][j]
                    for c_, c in enumerate(cols):
                        x = M[i, c]
                        rm[a_, c_] = shift(x, -e[i] - e[c] - self.ne[j]) if x != 0 else x
                rows.append(rm.T.dot(Bj))  # entries x s
            if not rows:
                continue
            Cm = np.concatenate(rows, axis=0)
            if float(lg2(Cm).max()) <= NEG / 2:
                continue
            rank, rp, cp, U = gauss_full(Cm, T, "probe conditions", "block %d: the entries of rows with a vanishing diagonal" % b, l0=0.0)
            if rank == 0:
                continue
            basis = np.empty((rank, s), dtype=object)
            for q in range(s):
                basis[:, cp[q]] = U[:rank, q]
        return found, basis, (fz, fnz)

    def probe_prepare(self, vars_, Bsf):
        """The probe's matrices G_q = sum_j Bs[j, q] F_bj / 2^ne_j on the rows left, in float64, each block's rows
        scaled by powers of two (the engine's: 2^-round(log2(sum_q |diagonal|) / 2)). Returns (block sizes, sum of
        squares per coordinate)."""
        s = Bsf.shape[1]
        at = {j: i for i, j in enumerate(vars_)}
        self.probe = {}
        n2 = np.zeros(s)
        sizes = []
        for b in sorted(self.blk):
            B = self.blk[b]
            k = B["k"]
            js = [j for j in vars_ if j in B["F"]]
            if k == 0 or not js:
                continue
            rows = np.nonzero(B["plive"])[0]
            if rows.size == 0:
                continue
            ix = np.ix_(rows, rows)
            G = np.zeros((s, rows.size, rows.size))
            for j in js:
                f = np.ldexp(B["F"][j][ix], -self.ne[j])
                G += Bsf[at[j], :][:, None, None] * f[None, :, :]
            mag = np.abs(np.einsum("qii->qi", G)).sum(axis=0)
            if not (np.abs(G).max() > 0):
                continue
            dexp = np.where(mag > 0, np.round(-np.log2(np.where(mag > 0, mag, 1.0)) / 2.0), 0.0).astype(int)
            G = np.ldexp(G, (dexp[:, None] + dexp[None, :])[None, :, :])
            n2 += (G * G).sum(axis=(1, 2))
            self.probe[b] = G
            sizes.append((b, int(rows.size)))
        return sizes, n2

    def probe_write(self, prefix, sexp, slot):
        """The probe's entries, coordinate q scaled by 2^sexp[q]; returns the traces."""
        s = len(sexp)
        tr = np.zeros(s)
        for q in range(s):
            with open("%s.q%04d.w%03d" % (prefix, q + 1, self.wid), "w") as fo:
                for b in sorted(self.probe):
                    G = np.ldexp(self.probe[b][q], int(sexp[q]))
                    tr[q] += float(np.trace(G))
                    nb = slot[b]
                    buf = []
                    for r, c in np.argwhere(np.triu(G) != 0):
                        buf.append("%d %d %d %d %.17e\n" % (q + 1, nb, r + 1, c + 1, G[r, c]))
                    fo.write("".join(buf))
        self.probe = {}
        return tr

    def newton(self, vars_, delta, rank_tol):
        """The last resort of the probe: its solution refined onto the rank pattern it shows. delta: the direction in
        normalised coordinates over vars_ (largest about 1). Per block where B_b(delta) is not zero: LDL^T of the
        scaled B_b in high precision, pivoting while the largest remaining diagonal exceeds rank_tol times the first
        (a float64 decision); the remainder S_b is what must vanish. Returns the Gauss-Newton pieces in float64:
        A[j, j'] = sum_b <G_j, G_j'> with G_j = K^T F_bj K the matrices on the kernel basis K = [X; I],
        g[j] = sum_b <G_j, S_b> as (array, binary exponent), the largest |S| as log2, the total rank, and the two
        margins of the float decisions (smallest pivot kept, largest diagonal left, relative to the first)."""
        m = len(vars_)
        at = {j: i for i, j in enumerate(vars_)}
        A = np.zeros((m, m))
        g = np.zeros(m)
        ge = None
        lres = NEG
        rank_total = 0
        kept, left = float("inf"), 0.0
        for b, B in self.blk.items():
            k = B["k"]
            js = [j for j in vars_ if j in B["M"] and delta[at[j]] != 0]
            if k == 0 or not js:
                continue
            e = B["e"]
            E = np.empty((k, k), dtype=object)
            E[:, :] = self.Z
            for j in js:
                z = B["NZ"][j]
                E[z] = E[z] + shift(delta[at[j]], -self.ne[j]) * B["M"][j][z]
            E = scale_sym(E, e)
            if float(lg2(E).max()) <= NEG / 2:
                continue
            perm = list(range(k))
            cols = []
            rank = 0
            d0 = None
            Am = E
            for t in range(k):
                dg = np.array([float(Am[i, i]) for i in range(t, k)])
                i = int(np.argmax(dg))
                if d0 is None:
                    d0 = float(np.abs(Am.astype(np.float64)).max())
                    if not d0 > 0:
                        break
                if dg[i] <= rank_tol * d0:
                    left = max(left, float(np.abs(dg).max()) / d0)
                    break
                kept = min(kept, float(dg[i]) / d0)
                i += t
                if i != t:
                    Am[[t, i], :] = Am[[i, t], :]
                    Am[:, [t, i]] = Am[:, [i, t]]
                    perm[t], perm[i] = perm[i], perm[t]
                    for cl in cols:
                        cl[t], cl[i] = cl[i], cl[t]
                pv = Am[t, t]
                col = np.empty(k, dtype=object)
                col[:] = self.Z
                col[t] = mpfr(1)
                if t + 1 < k:
                    l = Am[t + 1:, t] / pv
                    col[t + 1:] = l
                    nz = np.nonzero(l != 0)[0]
                    if nz.size:
                        Am[np.ix_(t + 1 + nz, t + 1 + nz)] -= np.outer(l[nz], Am[t + 1 + nz, t])
                    Am[t + 1:, t] = self.Z
                    Am[t, t + 1:] = self.Z
                cols.append(col)
                rank += 1
            rank_total += rank
            nC = k - rank
            if nC == 0:
                continue
            S = Am[rank:, rank:]
            ls = float(lg2(S).max())
            if ls <= NEG / 2:
                continue
            lres = max(lres, ls)
            es = int(math.floor(ls))
            Sf = np.empty((nC, nC))
            for i in range(nC):
                for c in range(nC):
                    x = S[i, c]
                    Sf[i, c] = float(shift(x, -es)) if x != 0 else 0.0
            P = perm[:rank]
            C = perm[rank:]
            if rank:
                L = np.stack(cols, axis=1)
                L11 = L[:rank, :]
                L21 = L[rank:, :]
                Xs = np.empty((rank, nC), dtype=object)
                for i in range(rank - 1, -1, -1):
                    acc = -L21[:, i]
                    if i + 1 < rank:
                        cl = L11[i + 1:, i]
                        nz = np.nonzero(cl != 0)[0]
                        if nz.size:
                            acc = acc - cl[nz].dot(Xs[i + 1 + nz, :])
                    Xs[i, :] = acc
                Xf = Xs.astype(np.float64)
            ev = np.array(e, dtype=np.int64)
            sc = -(ev[:, None] + ev[None, :])
            Gs = np.empty((len(js), nC * nC))
            for a_, j in enumerate(js):
                f = np.ldexp(B["F"][j], sc - self.ne[j])
                G = f[np.ix_(C, C)].copy()
                if rank:
                    fpc = f[np.ix_(P, C)]
                    t1 = Xf.T.dot(fpc)
                    G += t1 + t1.T + Xf.T.dot(f[np.ix_(P, P)]).dot(Xf)
                Gs[a_] = G.ravel()
            ix = [at[j] for j in js]
            A[np.ix_(ix, ix)] += Gs.dot(Gs.T)
            gb = Gs.dot(Sf.ravel())
            if ge is None or es > ge:
                if ge is not None:
                    g = np.ldexp(g, ge - es)
                ge = es
                g[ix] += gb
            else:
                g[ix] += np.ldexp(gb, es - ge)
        return A, g, ge, lres, rank_total, kept, left

    # ---- output
    def write(self, prefix, varmap, blockmap, digits):
        fmt = ".%de" % (digits - 1)
        n = 0
        for j, nj in sorted(varmap.items(), key=lambda t: t[1]):
            path = "%s.v%04d.w%03d" % (prefix, nj, self.wid)
            with open(path, "w") as fo:
                for b in sorted(self.blk):
                    B = self.blk[b]
                    M = B["M"].get(j)
                    if M is None or B["k"] == 0:
                        continue
                    nb = blockmap[b]
                    buf = []
                    for r, c in np.argwhere(np.triu(B["NZ"][j])):
                        buf.append("%d %d %d %d %s\n" % (nj, nb, r + 1, c + 1, format(M[r, c], fmt)))
                    fo.write("".join(buf))
                    n += len(buf)
        return n

    def blockinfo(self):
        return {b: dict(k=B["k"], k0=B["k0"], rows=B["rows"], mixed=B["mixed"], deficit=B["deficit"]) for b, B in self.blk.items()}

    def gaps(self):
        return {k: (g.zero, g.nonzero, g.n) for k, g in self.T.gaps.items()}, self.dropped_entries


def worker_main(wid, conn, args, sizes, lo, hi):
    try:
        w = Worker(wid, args, sizes, lo, hi)
    except Exception:
        conn.send(("err", traceback.format_exc()))
        return
    while True:
        msg = conn.recv()
        if msg is None:
            break
        cmd, a = msg
        try:
            res = getattr(w, cmd)(*a)
            if cmd != "load":
                conn.send(("ok", res))
        except Ambiguous as ex:
            conn.send(("amb", str(ex)))
        except Exception:
            conn.send(("err", "worker %d, %s:\n%s" % (wid, cmd, traceback.format_exc())))


class Pool:
    def __init__(self, args, sizes):
        nb = len(sizes)
        cost = [abs(k) ** 3 + 50 * abs(k) ** 2 + 1 for k in sizes]
        W = max(1, min(args.procs, nb))
        total = float(sum(cost))
        cuts = [0]
        acc = 0.0
        for b in range(nb):
            acc += cost[b]
            if len(cuts) < W and acc >= total * len(cuts) / W and b + 1 < nb:
                cuts.append(b + 1)
        cuts.append(nb)
        self.ranges = [(cuts[i] + 1, cuts[i + 1] + 1) for i in range(len(cuts) - 1)]
        self.owner = {}
        ctx = mp.get_context("fork")
        self.conns = []
        self.procs = []
        for wid, (lo, hi) in enumerate(self.ranges):
            for b in range(lo, hi):
                self.owner[b] = wid
            pc, cc = ctx.Pipe()
            p = ctx.Process(target=worker_main, args=(wid, cc, args, sizes, lo, hi), daemon=True)
            p.start()
            self.conns.append(pc)
            self.procs.append(p)

    def send_load(self, wid, lines):
        self.conns[wid].send(("load", (lines,)))

    def call(self, cmd, *a, per_worker=None):
        for wid, c in enumerate(self.conns):
            c.send((cmd, per_worker[wid] if per_worker is not None else a))
        out = []
        bad = None
        for c in self.conns:
            st, res = c.recv()
            if st != "ok" and bad is None:
                bad = (st, res)
            out.append(res)
        if bad:
            if bad[0] == "amb":
                raise Ambiguous(bad[1])
            raise RuntimeError(bad[1])
        return out

    def close(self):
        for c in self.conns:
            try:
                c.send(None)
            except Exception:
                pass
        for p in self.procs:
            p.join(timeout=10)


def read_header(f):
    comments = []
    line = f.readline()
    while line and (line.lstrip().startswith('"') or line.lstrip().startswith("*")):
        comments.append(line)
        line = f.readline()
    m = int(line.split()[0])
    nb = int(f.readline().split()[0])
    tr = str.maketrans("{}(),", "     ")
    sizes = [int(x) for x in f.readline().translate(tr).split()[:nb]]
    if len(sizes) != nb:
        raise RuntimeError("block structure line: %d sizes for %d blocks" % (len(sizes), nb))
    c = f.readline().translate(tr).split()[:m]
    if len(c) != m:
        raise RuntimeError("objective line: %d numbers for %d variables" % (len(c), m))
    return comments, m, nb, sizes, c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input")
    ap.add_argument("outdir")
    ap.add_argument("--objective", default=None, help="objective_constant.txt (default: beside the input)")
    ap.add_argument("--procs", type=int, default=max(1, len(os.sched_getaffinity(0))))
    ap.add_argument("--bits", type=int, default=1100)
    ap.add_argument("--digits", type=int, default=250)
    ap.add_argument("--zero", type=float, default=1e-190)
    ap.add_argument("--nonzero", type=float, default=1e-120)
    ap.add_argument("--no-recession", action="store_true", help="kernels and lineality alone")
    ap.add_argument("--no-probe", action="store_true", help="no search for directions of several variables")
    ap.add_argument("--sdpa", default=os.path.expanduser("~/su2bfss/bin/sdpa_dd"), help="SDPA-DD for the probe SDP")
    ap.add_argument("--face-tol", type=float, default=1e-8, help="float64: a diagonal at the probe's solution relative to what it could be")
    ap.add_argument("--rank-tol", type=float, default=1e-6, help="float64: the refinement's pivots relative to a block's largest entry")
    ap.add_argument("--no-write", action="store_true")
    ap.add_argument("--max-rounds", type=int, default=1000)
    args = ap.parse_args()
    set_bits(args.bits)
    os.makedirs(args.outdir, exist_ok=True)
    logf = open(os.path.join(args.outdir, "presolve.log"), "w")
    T0 = time.time()

    def note(s):
        line = "[%8.1f s] %s" % (time.time() - T0, s)
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    note("numpresolve: %s -> %s; %d bits, zero cut %g, nonzero cut %g, %d processes" %
         (args.input, args.outdir, args.bits, args.zero, args.nonzero, args.procs))
    f = open(args.input, "r")
    comments, m, nb, sizes, cstr = read_header(f)
    cvec = {j + 1: mpfr(x) for j, x in enumerate(cstr)}
    note("input: %d variables, %d blocks, %d rows, largest block %d" % (m, nb, sum(abs(k) for k in sizes), max(abs(k) for k in sizes)))
    pool = Pool(args, sizes)
    note("workers: %d, block ranges %s" % (len(pool.ranges), " ".join("%d-%d" % (lo, hi - 1) for lo, hi in pool.ranges[:12]) + (" ..." if len(pool.ranges) > 12 else "")))
    # the entries, in batches to the blocks' owners
    bufs = [[] for _ in pool.ranges]
    nlines = 0
    owner = pool.owner
    for line in f:
        sp = line.split(None, 2)
        if len(sp) < 3:
            continue
        w = owner[int(sp[1])]
        bufs[w].append(line)
        nlines += 1
        if len(bufs[w]) >= 20000:
            pool.send_load(w, bufs[w])
            bufs[w] = []
    for w, bf in enumerate(bufs):
        if bf:
            pool.send_load(w, bf)
    f.close()
    ss = {}
    for d in pool.call("sumsq"):
        for j, v in d.items():
            ss[j] = ss.get(j, 0.0) + v
    norm = {j: math.sqrt(v) for j, v in ss.items()}
    for j in range(0, m + 1):
        norm.setdefault(j, 1.0)
    note("read: %d entries" % nlines)
    pool.call("set_norms", norm)
    active = [j for j in range(1, m + 1)]
    kernel_rows = 0
    lineality = []
    recession = []
    status = "complete"

    def totals():
        st = pool.call("stats")
        used = {}
        for s in st:
            for j, n in s["used"].items():
                used[j] = used.get(j, 0) + n
        return dict(rows=sum(s["rows"] for s in st), blocks=sum(s["blocks"] for s in st), nnz=sum(s["nnz"] for s in st),
                    deficit=sum(s["deficit"] for s in st), deficit_blocks=sum((s["deficit_blocks"] for s in st), []), used=used)

    t = totals()
    note("as read: %d rows in %d blocks, %d entries (upper triangle)" % (t["rows"], t["blocks"], t["nnz"]))
    seed = 1
    rejected = set()
    nprobe = 0
    probe_dirs = 0
    leftover = False
    Tm = Tests(args.zero, args.nonzero)
    try:
        for rnd in range(args.max_rounds):
            # 1. common kernels
            tk = time.time()
            res = sum(pool.call("kernels", seed), [])
            seed += 1
            dk = sum(r[1] for r in res)
            if res:
                slow = sorted(res, key=lambda r: -r[3])[:3]
                note("kernels: %d rows dropped in %d blocks, %.1f s (slowest block %d: %.1f s)" %
                     (dk, sum(1 for r in res if r[1]), time.time() - tk, slow[0][0], slow[0][3]))
            else:
                note("kernels: nothing, %.1f s" % (time.time() - tk))
            if dk:
                kernel_rows += dk
                rejected = set()
                continue
            t = totals()
            note("reduce: %d kernel rows, %d lineality, %d recession variables (%d rows); %d rows in %d blocks, %d variables; random-rank deficit %d in %d blocks" %
                 (kernel_rows, len(lineality), len(recession), sum(r[2] for r in recession), t["rows"], t["blocks"], len(active), t["deficit"], len(t["deficit_blocks"])))
            # an objective variable no block uses: unbounded
            bad = [j for j in active if cvec[j] != 0 and t["used"].get(j, 0) == 0]
            if bad:
                status = "unbounded_or_infeasible (objective variable %d is in no block)" % bad[0]
                break
            # variables in no block and not in the objective: gone
            for j in [j for j in active if t["used"].get(j, 0) == 0]:
                active.remove(j)
                note("variable %d is in no block: removed" % j)
            # 2. lineality
            G = sum(pool.call("gram", active))
            w, V = np.linalg.eigh(G)
            note("lineality: Gram matrix of %d variables, eigenvalues %.3e to %.3e" % (len(active), w[0], w[-1]))
            if w[0] < 1e-9 * w[-1]:
                found = lineality_mp(pool, args, active, note)
                if found is not None:
                    a = found
                    ca = sum((cvec[j] * a[i] for i, j in enumerate(active)), mpfr(0))
                    amax = max(range(len(active)), key=lambda i: abs(a[i]))
                    if ca != 0 and lg2_scalar(ca) - lg2_scalar(a[amax]) > math.log2(args.zero):
                        status = "unbounded_or_infeasible (a lineality direction moves the objective)"
                        break
                    j = active[amax]
                    pool.call("drop_variable", j)
                    active.remove(j)
                    lineality.append(j)
                    note("lineality: a direction with largest component on variable %d: that variable fixed to 0" % j)
                    rejected = set()
                    continue
            if args.no_recession:
                break
            # 3. single-variable recession, from the last variable down
            cands = [j for j in reversed(active) if cvec[j] == 0 and j not in rejected]
            scr = pool.call("screen", cands)
            done = False
            for j in cands:
                signs = [s[j] for s in scr if s[j] is not None]
                if not signs or any(s == 0 for s in signs) or len(set(signs)) != 1:
                    continue
                sign = signs[0]
                tc = time.time()
                res = pool.call("confirm", {j: mpfr(sign)})
                if not all(r[0] for r in res):
                    blk = [r[1] for r in res if not r[0]][0]
                    note("recession: variable %d passed the float screen (sign %+d) but block %d is indefinite in high precision" % (j, sign, blk))
                    rejected.add(j)
                    continue
                tp = time.time()
                out = pool.call("project")
                pool.call("drop_variable", j)
                rows = sum(o[0] for o in out)
                slow = sorted(sum((o[1] for o in out), []), reverse=True)[:1]
                active.remove(j)
                recession.append((j, sign, rows))
                note("recession: variable %d (%s semidefinite everywhere), %d rows removed; test %.1f s, projection %.1f s%s" %
                     (j, "positive" if sign > 0 else "negative", rows, tp - tc, time.time() - tp,
                      " (slowest block %d: rank %d of %d, %.1f s)" % (slow[0][1], slow[0][2], slow[0][3], slow[0][0]) if slow else ""))
                rejected = set()
                done = True
                break
            if done:
                continue
            # 4. a direction of several variables: the conditions, then the probe SDP
            if args.no_probe:
                break
            nprobe += 1
            got = probe(pool, args, active, cvec, norm, note, Tm, os.path.join(args.outdir, "probe_%d" % nprobe))
            if got is None:
                break
            if got == "left":
                leftover = True
                break
            dn, fix, nvar = got
            tp = time.time()
            out = pool.call("project")
            pool.call("drop_variable", fix)
            rows = sum(o[0] for o in out)
            active.remove(fix)
            recession.append((fix, 0, rows))
            probe_dirs += 1
            note("recession: a direction of %d variables (probe %d), %d rows removed, variable %d fixed to 0; projection %.1f s" %
                 (nvar, nprobe, rows, fix, time.time() - tp))
            rejected = set()
    except Ambiguous as ex:
        status = "AMBIGUOUS: " + str(ex)
        note("STOPPED, a margin is not wide: " + str(ex))
    t = totals()
    gaps = {}
    dropped = 0
    for g, d in pool.call("gaps") + [({k: (g.zero, g.nonzero, g.n) for k, g in Tm.gaps.items()}, 0)]:
        dropped += d
        for k, (z, nz, n) in g.items():
            G_ = gaps.setdefault(k, Gap())
            G_.zero = max(G_.zero, z)
            G_.nonzero = min(G_.nonzero, nz)
            G_.n += n
    if leftover and status == "complete":
        status = "complete, but a recession direction of several variables is LEFT (see the probe lines); the solver may drift"
    note("status: %s" % status)
    note("result: %d variables (of %d), %d blocks (of %d), %d rows (of %d), %d entries; %d kernel rows, %d lineality, %d recession variables (%s rows)" %
         (len(active), m, t["blocks"], nb, t["rows"], sum(abs(k) for k in sizes), t["nnz"], kernel_rows, len(lineality), len(recession),
          ", ".join(str(r[2]) for r in recession) or "0"))
    note("random-rank deficit left (null at a random point, no common kernel): %d rows in %d blocks%s" %
         (t["deficit"], len(t["deficit_blocks"]), "".join(" [block %d: %d of %d]" % x for x in sorted(t["deficit_blocks"])[:12])))
    for k in sorted(gaps):
        note("margins, %s: %s" % (k, gaps[k].text()))
    note("entries set to zero at the cut: %d" % dropped)
    left = [j for j in active if cvec[j] == 0]
    note("recession: %d directions in all, %d of them of several variables from %d probes; %d variables with c = 0 remain%s" %
         (len(recession), probe_dirs, nprobe, len(left), "" if not args.no_probe else " (directions of several variables NOT searched)"))
    info = {}
    for d in pool.call("blockinfo"):
        info.update(d)
    summary = dict(status=status, variables_in=m, variables_out=len(active), blocks_in=nb, blocks_out=t["blocks"],
                   rows_in=sum(abs(k) for k in sizes), rows_out=t["rows"], entries_out=t["nnz"], kernel_rows=kernel_rows,
                   lineality=lineality, recession=[dict(variable=j, sign=s, rows=r) for j, s, r in recession], probes=nprobe, probe_directions=probe_dirs,
                   deficit=t["deficit"], deficit_blocks=sorted(t["deficit_blocks"]), active=active,
                   margins={k: dict(largest_zero_log10=g.zero, smallest_nonzero_log10=g.nonzero, decisions=g.n) for k, g in gaps.items()},
                   seconds=time.time() - T0, bits=args.bits, zero=args.zero, nonzero=args.nonzero)
    ok = status.startswith("complete")
    if ok and not args.no_write:
        tw = time.time()
        varmap = {0: 0}
        for i, j in enumerate(active):
            varmap[j] = i + 1
        live = [b for b in range(1, nb + 1) if info[b]["k"] > 0]
        blockmap = {b: i + 1 for i, b in enumerate(live)}
        prefix = os.path.join(args.outdir, "body")
        n = sum(pool.call("write", prefix, varmap, blockmap, args.digits))
        body = prefix + ".all"
        with open(body, "wb") as fo:
            for nj in range(0, len(active) + 1):
                for wid in range(len(pool.ranges)):
                    p = "%s.v%04d.w%03d" % (prefix, nj, wid)
                    with open(p, "rb") as fi:
                        shutil.copyfileobj(fi, fo, 1 << 24)
                    os.remove(p)
        # the objective file beside the input
        objfile = args.objective or os.path.join(os.path.dirname(os.path.abspath(args.input)), "objective_constant.txt")
        c0 = "0"
        if os.path.exists(objfile):
            for line in open(objfile):
                if line.startswith("c0"):
                    c0 = line.split(None, 1)[1].strip()
        objvars = [varmap[j] for j in active if cvec[j] != 0]
        for sense in ("min", "max"):
            d = os.path.join(args.outdir, sense)
            os.makedirs(d, exist_ok=True)
            with open(os.path.join(d, "problem_exact.dat-s"), "wb") as fo:
                head = '"numpresolve of %s: X = sum_j F_j w_j - F_0, %s c . w, %d digits"\n' % (os.path.basename(os.path.dirname(os.path.abspath(args.input))) or "input", "min" if sense == "min" else "min -", args.digits)
                head += "%d\n%d\n%s\n" % (len(active), len(live), " ".join(str(info[b]["k"]) for b in live))
                cs = []
                for j in active:
                    x = cvec[j] if sense == "min" else -cvec[j]
                    cs.append("0" if x == 0 else ("%d" % int(x) if x == int(x) else format(x, ".%de" % (args.digits - 1))))
                head += " ".join(cs) + "\n"
                fo.write(head.encode())
                with open(body, "rb") as fi:
                    shutil.copyfileobj(fi, fo, 1 << 24)
            with open(os.path.join(d, "objective_constant.txt"), "w") as fo:
                fo.write("c0 %s\nsense %s\nbound c0 %s objValDual\n" % (c0, sense, "+" if sense == "min" else "-"))
                if len(objvars) == 1:
                    fo.write("objvar %d (variable %d of problem_exact.dat-s is the objective c . w itself, without c0)\n" % (objvars[0], objvars[0]))
        os.remove(body)
        with open(os.path.join(args.outdir, "vars.map"), "w") as fo:
            fo.write("# new variable, variable of the input\n")
            for j in active:
                fo.write("%d\t%d\n" % (varmap[j], j))
        with open(os.path.join(args.outdir, "blocks.map"), "w") as fo:
            fo.write("# new block, block of the input, rows, rows of the input, rows are input rows (1) or combinations after a recession cut (0), kept rows\n")
            for b in live:
                fo.write("%d\t%d\t%d\t%d\t%d\t%s\n" % (blockmap[b], b, info[b]["k"], info[b]["k0"], 0 if info[b]["mixed"] else 1, " ".join(str(x) for x in info[b]["rows"])))
        note("written: %d entries to %s/{min,max}/problem_exact.dat-s, %.1f s" % (n, args.outdir, time.time() - tw))
        summary["seconds"] = time.time() - T0
    with open(os.path.join(args.outdir, "presolve.json"), "w") as fo:
        json.dump(summary, fo, indent=1)
    pool.close()
    note("done in %.1f s" % (time.time() - T0))
    logf.close()
    sys.exit(0 if status == "complete" else (4 if ok else 3))


def normalise_columns(Bs):
    for q in range(Bs.shape[1]):
        l = float(lg2(Bs[:, q]).max())
        if l <= NEG / 2:
            continue
        sh = -int(round(l))
        for i in range(Bs.shape[0]):
            if Bs[i, q] != 0:
                Bs[i, q] = shift(Bs[i, q], sh)
    return Bs


def probe(pool, args, active, cvec, norm, note, T, workdir):
    """A recession direction of several variables, as the engine's probe_direction but numerical: the subspace of
    c . d = 0 cut down by the conditions (rows whose diagonal vanishes on the subspace vanish), then, if more than
    one dimension is left, the probe SDP (SDPA-DD on float64 images: maximise the scaled trace of B(d) >= 0 under
    trace <= 1), its solution taken in the subspace's coordinates, so it lies in the subspace to full precision. The
    direction is accepted only when every B_b(d) passes the high-precision semidefinite test.
    Returns (direction {variable: normalised coefficient}, the variable to fix, its number of variables) or None."""
    t0 = time.time()
    vars_ = list(active)
    m = len(vars_)
    ne = {j: int(round(math.log2(norm[j]))) if norm[j] > 0 else 0 for j in vars_}
    crow = np.empty((1, m), dtype=object)
    for i, j in enumerate(vars_):
        crow[0, i] = shift(cvec[j], -ne[j]) if cvec[j] != 0 else mpfr(0)
    if any(x != 0 for x in crow[0]):
        rank, rp, cp, U = gauss_full(crow, T, "probe conditions", "the objective row")
        Bs = null_from_u(U, rank, cp)
    else:
        Bs = np.empty((m, m), dtype=object)
        Bs[:, :] = mpfr(0)
        for i in range(m):
            Bs[i, i] = mpfr(1)
    pool.call("probe_start")
    state = dict(rounds=0, dead=0, fz=0.0, fnz=float("inf"))

    def cut(Bs, y=None, tol=0.0):
        """The conditions to a fixed point; with y, first the rows whose diagonal vanishes at y (float64)."""
        while Bs.shape[1] > 0:
            state["rounds"] += 1
            res = pool.call("conditions", vars_, Bs, y, tol)
            if y is not None:
                state["fz"] = max(state["fz"], max(r[2][0] for r in res))
                state["fnz"] = min(state["fnz"], min(r[2][1] for r in res))
            y = None
            nd = sum(r[0] for r in res)
            state["dead"] += nd
            rows = [r[1] for r in res if r[1] is not None]
            if rows:
                Cm = np.concatenate(rows, axis=0)
                rank, rp, cp, U = gauss_full(Cm, T, "probe conditions", "the conditions of round %d" % state["rounds"], l0=0.0)
                if rank:
                    Bs = normalise_columns(Bs.dot(null_from_u(U, rank, cp))) if rank < Bs.shape[1] else np.empty((m, 0), dtype=object)
            if nd == 0:
                break
        return Bs

    Bs = cut(Bs)
    rounds, dead = state["rounds"], state["dead"]
    s = Bs.shape[1]
    head = "probe: %d variables: %d after the conditions (%d rounds, %d rows vanish)" % (m, s, rounds, dead)
    if s == 0:
        note(head + "; none left; %.1f s" % (time.time() - t0))
        return None

    def accept(delta, what):
        dn = {j: delta[i] for i, j in enumerate(vars_) if delta[i] != 0}
        res = pool.call("confirm", dn)
        if all(r[0] for r in res) and sum(r[2] for r in res) > 0:
            fix = max(dn, key=lambda j: abs(dn[j]))
            return dn, fix, len(dn)
        bad = [r[1] for r in res if not r[0]]
        note("probe: %s is not semidefinite in high precision%s" % (what, " (block %d)" % bad[0] if bad else " (it is zero in every block)"))
        return None

    if s == 1:
        for sg in (1, -1):
            got = accept([sg * x for x in Bs[:, 0]], "the one direction left (sign %+d)" % sg)
            if got:
                note(head + "; that direction is semidefinite (sign %+d, %d variables); %.1f s" % (sg, got[2], time.time() - t0))
                return got
        note(head + "; no direction; %.1f s" % (time.time() - t0))
        return None
    # the probe SDP, again inside the face when its direction is not accepted (the engine: at most three rounds)
    os.makedirs(workdir, exist_ok=True)
    import re
    import subprocess

    def solve_sdp(Bs, tag):
        s = Bs.shape[1]
        res = pool.call("probe_prepare", vars_, Bs.astype(np.float64))
        blocks = sorted(sum((r[0] for r in res), []))
        n2 = sum(r[1] for r in res)
        if not blocks:
            return None, None, "no block has a variable on the subspace"
        slot = {b: i + 1 for i, (b, k) in enumerate(blocks)}
        sexp = [int(round(-0.5 * math.log2(x))) if x > 0 else 0 for x in n2]
        prefix = os.path.join(workdir, "probe_body")
        tr = sum(pool.call("probe_write", prefix, sexp, slot))
        nb = len(blocks)
        pfile = os.path.join(workdir, "probe%s.dat-s" % tag)
        with open(pfile, "wb") as fo:
            fo.write(('"numpresolve recession probe"\n%d\n%d\n%s 1\n%s\n' % (s, nb + 1, " ".join(str(k) for b, k in blocks),
                                                                        " ".join("%.17e" % -x for x in tr))).encode())
            for q in range(s):
                for wid in range(len(pool.ranges)):
                    pq = "%s.q%04d.w%03d" % (prefix, q + 1, wid)
                    with open(pq, "rb") as fi:
                        shutil.copyfileobj(fi, fo, 1 << 24)
                    os.remove(pq)
            for q in range(s):
                if tr[q] != 0.0:
                    fo.write(("%d %d 1 1 %.17e\n" % (q + 1, nb + 1, -tr[q])).encode())
            fo.write(("0 %d 1 1 -1\n" % (nb + 1)).encode())
        with open(os.path.join(workdir, "probe_param.sdpa"), "w") as fo:
            for v, c in ((200, "unsigned int maxIteration"), (1e-15, "double 0.0 < epsilonStar"), (1e2, "double 0.0 < lambdaStar"),
                         (2.0, "double 1.0 < omegaStar"), (-1e5, "double lowerBound"), (1e5, "double upperBound"),
                         (0.1, "double 0.0 <= betaStar < 1.0"), (0.3, "double 0.0 <= betaBar < 1.0, betaStar <= betaBar"),
                         (0.9, "double 0.0 < gammaStar < 1.0"), (1e-15, "double 0.0 < epsilonDash")):
                fo.write(("%d  %s\n" % (v, c)) if isinstance(v, int) else ("%.6e  %s\n" % (v, c)))
        env = dict(os.environ, OMP_NUM_THREADS=str(args.procs))
        ts = time.time()
        so_path = os.path.join(workdir, "probe%s_stdout.txt" % tag)
        out_path = os.path.join(workdir, "probe%s.out" % tag)
        with open(so_path, "w") as so:
            rc = subprocess.call([args.sdpa, "-ds", pfile, "-o", out_path, "-p", os.path.join(workdir, "probe_param.sdpa")],
                                 stdout=so, stderr=subprocess.STDOUT, env=env)
        text = open(so_path).read() + "\n" + (open(out_path).read() if os.path.exists(out_path) else "")
        ph = re.findall(r"phase\.value\s*=\s*([A-Za-z_]+)", text)
        ov = re.findall(r"objValPrimal\s*=\s*([+-]?[0-9.eE+-]+)", text)
        value = -float(ov[-1]) if ov else float("nan")
        info = "SDP of %d coordinates, %d blocks, %d rows: %s value %.6e (exit %d, %.1f s)" % (s, nb, sum(k for b, k in blocks), ph[-1] if ph else "?", value, rc, time.time() - ts)
        if not (value > 0.5):
            return value, None, info
        at = text.find("xVec")
        lb = text.find("{", at)
        rb = text.find("}", lb)
        u = [float(x) for x in text[lb + 1:rb].replace("\n", " ").split(",") if x.strip()]
        if len(u) != s:
            return value, None, info + "; the solver's xVec has %d numbers" % len(u)
        return value, np.array([math.ldexp(u[q], sexp[q]) for q in range(s)]), info

    def point(Bs, yf):
        y = [mpfr(float(x)) for x in yf]
        delta = [sum((Bs[i, q] * y[q] for q in range(Bs.shape[1])), mpfr(0)) for i in range(m)]
        lmax = max(lg2_scalar(x) for x in delta)
        return [shift(x, -int(round(lmax))) if x != 0 else x for x in delta]

    got = None
    exists = False
    for rnd in range(4):
        if Bs.shape[1] == 1:
            for sg in (1, -1):
                got = accept([sg * x for x in Bs[:, 0]], "the one direction left (sign %+d)" % sg)
                if got:
                    break
            break
        value, yf, info = solve_sdp(Bs, "" if rnd == 0 else "_%d" % (rnd + 1))
        head += "; " + info
        if yf is None:
            break
        exists = True
        delta = point(Bs, yf)
        got = accept(delta, "the probe's direction")
        if got:
            break
        # its face: the rows whose diagonal vanishes at the solution vanish on the whole face (float64, --face-tol);
        # the solution's coordinates in the face by least squares, so the point lies in the face to full precision
        before = Bs.shape[1]
        dfl = np.array([float(x) for x in delta])
        Bs = cut(Bs, y=list(yf), tol=args.face_tol)
        note("probe: face step: %d of %d dimensions left (%d rows vanish in all); float decisions: largest zero %.1e, smallest nonzero %.1e" %
             (Bs.shape[1], before, state["dead"], state["fz"], state["fnz"]))
        if Bs.shape[1] == 0 or Bs.shape[1] == before:
            break
        yf = np.linalg.lstsq(Bs.astype(np.float64), dfl, rcond=None)[0]
        got = accept(point(Bs, yf), "the probe's direction in its face of %d dimensions" % Bs.shape[1])
        if got:
            break
    if not got and exists and Bs.shape[1] > 0 and yf is not None and len(yf) == Bs.shape[1]:
        yr = newton_refine(pool, args, vars_, Bs, yf, note, T)
        if yr is not None:
            got = accept(point(Bs, yr), "the refined direction")
    if got:
        note(head + "; a direction of %d variables is semidefinite in high precision; %.1f s" % (got[2], time.time() - t0))
        return got
    if exists:
        note(head + "; A DIRECTION EXISTS BUT NONE WAS ACCEPTED (not by the face steps, not by the refinement); %.1f s" % (time.time() - t0))
        return "left"
    note(head + "; no direction; %.1f s" % (time.time() - t0))
    return None


def newton_refine(pool, args, vars_, Bs, yf, note, T):
    """The probe's solution y (float64 coordinates in the basis Bs) lies near a face that the diagonal conditions did
    not single out (kernel vectors that are no coordinate rows). Gauss-Newton onto the set where every block keeps the
    rank it shows at y: the remainders of the pivoted LDL^T must vanish. Jacobian in float64, residual in high
    precision, least-norm steps (the set has the face's dimension). Returns the refined coordinates or None."""
    s = Bs.shape[1]
    m = len(vars_)
    Bsf = Bs.astype(np.float64)
    y = [mpfr(float(x)) for x in yf]
    d = [sum((Bs[i, q] * y[q] for q in range(s)), mpfr(0)) for i in range(m)]
    sh = -int(round(max(lg2_scalar(x) for x in d)))
    y = [shift(x, sh) if x != 0 else x for x in y]
    hist = []
    for it in range(80):
        delta = [sum((Bs[i, q] * y[q] for q in range(s)), mpfr(0)) for i in range(m)]
        res = pool.call("newton", vars_, delta, args.rank_tol)
        lres = max(r[3] for r in res)
        kept = min(r[5] for r in res)
        left = max(r[6] for r in res)
        hist.append(lres)
        stalled = it >= 6 and lres > hist[-4] - 10  # no progress over three steps
        if lres <= T.lz - 150 or (stalled and lres <= T.lz - 20):
            note("probe: refinement: remainder 1e%.0f after %d steps (ranks %d; float decisions: smallest pivot kept %.1e, largest diagonal left %.1e)" %
                 (lres * L10, it, sum(r[4] for r in res), kept, left))
            return y
        if stalled:
            break
        ge = max(r[2] for r in res if r[2] is not None)
        A = sum(r[0] for r in res)
        g = sum(np.ldexp(r[1], r[2] - ge) for r in res if r[2] is not None)
        As = Bsf.T.dot(A).dot(Bsf)
        gs = Bsf.T.dot(g)
        w, V = np.linalg.eigh(As)
        keep = w > 1e-10 * w[-1]
        dy = -V[:, keep].dot(V[:, keep].T.dot(gs) / w[keep])
        y = [y[q] + shift(mpfr(float(dy[q])), ge) for q in range(s)]
    note("probe: refinement did not converge: remainders 1e%s" % ", 1e".join("%.0f" % (x * L10) for x in hist[-6:]))
    return None


def lineality_mp(pool, args, active, note):
    """The Gram matrix is nearly singular in float64: decide in high precision. Sample positions, the rank of the
    variables' values there; a candidate null vector is confirmed on every block."""
    T = Tests(args.zero, args.nonzero)
    per = 4
    for attempt in range(4):
        samples = sum(pool.call("sample", active, per), [])
        if not samples:
            return None
        Mx = np.array([col for _, col in samples], dtype=object)  # positions x variables
        rank, rp, cp, U = gauss_full(Mx, T, "lineality", "the variables' values at %d sampled entries" % len(samples))
        if rank == len(active):
            note("lineality: none (rank %d of %d at %d sampled entries; %s)" % (rank, len(active), len(samples), T.gap("lineality").text()))
            return None
        N = null_from_u(U, rank, cp)
        a = list(N[:, 0])
        res = max(pool.call("residual", active, a), key=lambda x: x[0])
        la = max(lg2_scalar(x) for x in a)
        if T.is_zero("lineality", res[0] - la, "a candidate direction's residual over all blocks"):
            return a
        per *= 4
        note("lineality: a candidate from %d sampled entries is not one over all blocks (residual 1e%.0f): more samples" % (len(samples), (res[0] - la) * L10))
    raise Ambiguous("lineality: the sampled test did not settle")


if __name__ == "__main__":
    main()
