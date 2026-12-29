#!/usr/bin/env python3
"""kfr: the engine's exact reductions (docs/SDP.md section 1 "reduce"; solve_step.cpp) done in KEY coordinates, without the
exact solved map (2026-11-26; SU(3) L12: ~37,500 keys, ~36,000 rows, ~1,000-1,900 free keys; the map
would be hundreds of GB of tall rationals).

Every test runs on the affine space {E y = 0, y_unit = 1} modulo a prime p (one null-space basis N of E mod p, then
products), every object kept is exact and sparse in key coordinates:
 - common kernels (moment side): the kernel of each block at three random affine points mod p; the rows at the kernel's
   echelon pivots are dropped (a principal submatrix; exact: M v = 0 identically makes those rows combinations);
 - lineality: directions d (E d = 0, d_unit = 0) with every block B_b(d) = 0 (mod p null space of the stacked entries);
   both observables must vanish on them; cut by the exact equalities y_k = 0 at the pivot keys of their echelon form;
 - recession directions (dual side), graded as the engine's MQM_PROBE_GRADED: for G from the largest valley growth 2g
   down, the subspace V = {d : E d = 0, d_k = 0 for keys of 2g < G, c_x.d = c_y.d = 0}, mod p; rows whose diagonal
   vanishes on V force their entries to vanish (repeated); then V is computed EXACTLY on its support (keys where some
   vector of V is nonzero mod p), the probe SDP (max sum_b tr(D B_b(d) D), B_b(d) >= 0, that sum <= 1) solved by SDPA-DD,
   the optimal face's zero rows added as conditions, d* rounded in the face's exact basis (continued fractions) and
   accepted when every B_b(d) is exactly PSD and some is nonzero; each block is then projected onto ker B_b(d) (an exact
   integer congruence) and d becomes a lineality direction (cut as above).
Output: a prepare-like JSON+npz state for `kexport.py` (the numerical map and the SDPA file).

usage: kfr.py PREPARE_PAYLOAD ROWS_PAYLOAD OUTDIR [--x x2] [--y kinetic_per_component] [--sdpa SDPA_DD] [--threads T]
       [--grades 24,22,...] [--rref RREF_FILE (SparseRREF Zp output of E, for large levels)]
"""
import json
import os
import pickle
import random
import subprocess
import sys
import time
from fractions import Fraction

import numpy as np
import flint

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from su2elim import read_section, section_lines  # noqa: E402

P = 2147483647  # 2^31 - 1: residues < 2^31, products < 2^62 fit int64
T0 = time.time()
RNG = random.Random(20261126)
NPRNG = np.random.default_rng(20261126)


def log(msg):
    print(f"[{time.time() - T0:8.1f} s] {msg}", flush=True)


def arg(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


def fr(s):
    return Fraction(s)


def qi(s):
    """the engine's Gaussian rational text -> (re, im) Fractions"""
    if not s.endswith("i"):
        return Fraction(s), Fraction(0)
    body = s[:-1]
    k = max(body.rfind("+"), body.rfind("-"))
    re_s, im_s = ("", body) if k <= 0 else (body[:k], body[k:])
    if im_s in ("", "+"):
        im = Fraction(1)
    elif im_s == "-":
        im = Fraction(-1)
    else:
        im = Fraction(im_s.lstrip("+"))
    return (Fraction(re_s) if re_s else Fraction(0)), im


def modp(q):
    return (q.numerator % P) * pow(q.denominator % P, -1, P) % P


def table(payload, name):
    return [l.split("\t") for l in read_section(payload, name).decode("latin-1").split("\n")[1:] if l]


# ---------------------------------------------------------------------------------------------------------- mod p
def nm(a):
    """numpy int64 2-d array -> nmod_mat"""
    r, c = a.shape
    return flint.nmod_mat(r, c, [int(x) for x in a.ravel()], P)


def to_np(m):
    return np.array([int(x) for x in m.entries()], dtype=np.int64).reshape(m.nrows(), m.ncols())


def nullspace_rows(a):
    """the null space of a (r x c, mod p) as rows (k x c) in reduced echelon form, and its pivot columns. A tall a is
    first compressed by a random combination of its rows (2c + 16 of them: the same null space unless the random
    rows are unlucky, probability ~ c / p)"""
    if a.shape[0] > 2 * a.shape[1] + 16 and a.shape[0] * a.shape[1] > 2_000_000:
        rnd = NPRNG.integers(0, P, size=(2 * a.shape[1] + 16, a.shape[0]), dtype=np.int64)
        a = matmul_mod(rnd, a)
    if a.shape[0] == 0:
        ns = np.eye(a.shape[1], dtype=np.int64)
    else:
        X, k = nm(a).nullspace()
        if k == 0:
            return np.zeros((0, a.shape[1]), dtype=np.int64), []
        ns = to_np(X)[:, :k].T.copy()
    R, rk = nm(ns).rref()
    R = to_np(R)[:rk]
    piv = [int(np.nonzero(R[i])[0][0]) for i in range(rk)]
    return R, piv


def rank_modp(a):
    return 0 if a.shape[0] == 0 else nm(a).rank()


def matmul_mod(a, b):
    """(a @ b) mod p for residues < 2^31, exactly, by float64 BLAS: both split into 16-bit halves (products < 2^32,
    inner chunks of 2^20 terms keep every sum below 2^52)"""
    a = np.asarray(a, dtype=np.int64) % P
    b = np.asarray(b, dtype=np.int64) % P
    a0, a1 = (a & 0xFFFF).astype(np.float64), (a >> 16).astype(np.float64)
    b0, b1 = (b & 0xFFFF).astype(np.float64), (b >> 16).astype(np.float64)
    out = np.zeros((a.shape[0], b.shape[1]), dtype=np.int64)
    step = 1 << 20
    s16, s32 = 65536 % P, (65536 * 65536) % P
    for s in range(0, a.shape[1], step):
        e = slice(s, s + step)
        c00 = (a0[:, e] @ b0[e]).astype(np.int64) % P
        c01 = ((a0[:, e] @ b1[e]).astype(np.int64) + (a1[:, e] @ b0[e]).astype(np.int64)) % P
        c11 = (a1[:, e] @ b1[e]).astype(np.int64) % P
        out = (out + c00 + (c01 * s16) % P + (c11 * s32) % P) % P
    return out


# ---------------------------------------------------------------------------------------------------------- blocks
class Block:
    """a block in its current coordinates: records (lo <= hi, key, exact value) as numpy arrays (values as Fractions in
    an object array), plus residues mod p and floats"""

    def __init__(self, b, n, label, lo, hi, key, val):
        self.b, self.n, self.label = b, n, label
        self.set(lo, hi, key, val)

    def set(self, lo, hi, key, val):
        self.lo, self.hi, self.key = np.asarray(lo, np.int64), np.asarray(hi, np.int64), np.asarray(key, np.int64)
        self.val = np.asarray(val, dtype=object)
        self.vp = np.array([modp(v) for v in self.val], dtype=np.int64) if len(self.val) else np.zeros(0, np.int64)
        self.vf = np.array([ffloat(v) for v in self.val], dtype=np.float64) if len(self.val) else np.zeros(0)
        self._rows = None

    def row_records(self, i):
        """indices of the records in row (or column) i"""
        if self._rows is None:
            idx = np.concatenate([np.arange(len(self.lo)), np.arange(len(self.lo))[self.lo != self.hi]])
            rr = np.concatenate([self.lo, self.hi[self.lo != self.hi]])
            o = np.argsort(rr, kind="stable")
            st = np.searchsorted(rr[o], np.arange(self.n + 1))
            self._rows = (idx[o], st)
        idx, st = self._rows
        return idx[st[i]:st[i + 1]]

    def at(self, y):
        """the block at key values y (mod p), n x n"""
        M = np.zeros((self.n, self.n), dtype=np.int64)
        if len(self.lo):
            t = (self.vp * y[self.key]) % P
            np.add.at(M, (self.lo, self.hi), t)
            off = self.lo != self.hi
            np.add.at(M, (self.hi[off], self.lo[off]), t[off])
        return M % P

    def keep_rows(self, keep):
        """principal submatrix on rows `keep` (sorted)"""
        idx = -np.ones(self.n, dtype=np.int64)
        idx[np.array(keep, dtype=np.int64)] = np.arange(len(keep))
        m = (idx[self.lo] >= 0) & (idx[self.hi] >= 0)
        lo, hi = idx[self.lo[m]], idx[self.hi[m]]
        self.n = len(keep)
        self.set(np.minimum(lo, hi), np.maximum(lo, hi), self.key[m], self.val[m])

    def exact_at(self, d):
        """the block at exact key values d (dict key -> Fraction), as a list of lists of Fractions"""
        M = [[Fraction(0)] * self.n for _ in range(self.n)]
        sel = np.nonzero(np.isin(self.key, np.fromiter(d.keys(), dtype=np.int64)))[0] if d else []
        for t in sel:
            v = self.val[t] * d[int(self.key[t])]
            a, c = int(self.lo[t]), int(self.hi[t])
            M[a][c] += v
            if a != c:
                M[c][a] += v
        return M

    def project(self, S, vecs):
        """the block on ker of a PSD direction matrix supported on rows S: the other rows kept as they are, the rows S
        replaced by the combinations vecs (each a list over S, the kernel of the direction's S x S part); records
        stay sparse (only those touching S are rewritten)"""
        Sset = {int(r): i for i, r in enumerate(S)}
        comp = [i for i in range(self.n) if i not in Sset]
        newidx = -np.ones(self.n, dtype=np.int64)
        newidx[np.array(comp, dtype=np.int64)] = np.arange(len(comp))
        k = len(vecs)
        base = len(comp)
        acc = {}
        inS_lo = np.isin(self.lo, np.array(S, dtype=np.int64))
        inS_hi = np.isin(self.hi, np.array(S, dtype=np.int64))
        keep = ~inS_lo & ~inS_hi
        lo, hi = newidx[self.lo[keep]], newidx[self.hi[keep]]
        out_lo, out_hi, out_key, out_val = list(lo), list(hi), list(self.key[keep]), list(self.val[keep])
        for t in np.nonzero(~keep)[0]:
            a, c, key, val = int(self.lo[t]), int(self.hi[t]), int(self.key[t]), self.val[t]
            if a in Sset and c in Sset:
                pa, pc = Sset[a], Sset[c]
                for j in range(k):
                    for l in range(j, k):
                        w = vecs[j][pa] * vecs[l][pc] + (vecs[j][pc] * vecs[l][pa] if a != c else 0)
                        if w:
                            kk = (base + j, base + l, key)
                            acc[kk] = acc.get(kk, 0) + val * w
            else:
                sidx, other = (a, c) if a in Sset else (c, a)
                ps, no = Sset[sidx], int(newidx[other])
                for j in range(k):
                    w = vecs[j][ps]
                    if w:
                        kk = (no, base + j, key)
                        acc[kk] = acc.get(kk, 0) + val * w
        for (x, y, key), val in acc.items():
            if val:
                out_lo.append(min(x, y)), out_hi.append(max(x, y)), out_key.append(key), out_val.append(Fraction(val))
        self.n = base + k
        self.set(out_lo, out_hi, out_key, out_val)

    def congruence(self, T):
        """the block replaced by T^T M T (T: n x k integer matrix, numpy object), records exact"""
        n, k = T.shape
        out = {}
        for key in np.unique(self.key):
            sel = np.nonzero(self.key == key)[0]
            G = [[Fraction(0)] * n for _ in range(n)]
            for t in sel:
                a, c, v = int(self.lo[t]), int(self.hi[t]), self.val[t]
                G[a][c] += v
                if a != c:
                    G[c][a] += v
            den = 1
            for row in G:
                for v in row:
                    if v:
                        den = _lcm(den, v.denominator)
            Gi = flint.fmpz_mat(n, n, [int(v * den) for row in G for v in row])
            Ti = flint.fmpz_mat(n, k, [int(x) for x in T.ravel()])
            H = Ti.transpose() * Gi * Ti
            for a in range(k):
                for c in range(a, k):
                    h = int(H[a, c])
                    if h:
                        out.setdefault((a, c), []).append((int(key), Fraction(h, den)))
        lo, hi, key, val = [], [], [], []
        for (a, c), lst in out.items():
            for kk, v in lst:
                lo.append(a), hi.append(c), key.append(kk), val.append(v)
        self.n = k
        self.set(lo, hi, key, val)


def _lcm(a, b):
    from math import gcd
    return a * b // gcd(a, b)


def ffloat(q):
    """a Fraction as a float, also when numerator and denominator are beyond float range"""
    try:
        return float(q)
    except OverflowError:
        import math
        if q == 0:
            return 0.0
        e = q.numerator.bit_length() - q.denominator.bit_length()
        return math.ldexp(float(Fraction(q.numerator, q.denominator << e) if e > 0 else Fraction(q.numerator << -e, q.denominator)), e)


def nullspace_q(Ai):
    """the null space of an integer (fmpz) or rational (fmpq) matrix as primitive integer vectors, from its reduced
    echelon form (a 1 at each free column: small entries), as an int64-free list of lists of Python ints (columns)"""
    from math import gcd
    A = flint.fmpq_mat(Ai) if not isinstance(Ai, flint.fmpq_mat) else Ai
    R, rk = A.rref()
    n = A.ncols()
    piv = []
    for i in range(rk):
        for j in range(n):
            if R[i, j] != 0:
                piv.append(j)
                break
    free = [j for j in range(n) if j not in set(piv)]
    vecs = []
    for j in free:
        v = [Fraction(0)] * n
        v[j] = Fraction(1)
        for i, pc in enumerate(piv):
            q = R[i, j]
            if q != 0:
                v[pc] = -Fraction(int(q.p), int(q.q))
        den = 1
        for q in v:
            den = _lcm(den, q.denominator)
        iv = [int(q * den) for q in v]
        g = 0
        for x in iv:
            g = gcd(g, abs(x))
        vecs.append([x // g for x in iv])
    return vecs


def exact_psd(M):
    """+1 PSD (exact elimination), 0 not PSD; M a list of lists of Fractions (symmetric)"""
    A = [row[:] for row in M]
    n = len(A)
    alive = list(range(n))
    while alive:
        piv = None
        for i in alive:
            if A[i][i] < 0:
                return 0
            if A[i][i] > 0 and piv is None:
                piv = i
        if piv is None:
            return 1 if all(A[i][j] == 0 for i in alive for j in alive) else 0
        for i in alive:
            if A[i][i] == 0 and any(A[i][j] != 0 for j in alive):
                return 0
        p = A[piv][piv]
        rest = [i for i in alive if i != piv]
        for i in rest:
            f = A[i][piv] / p
            if f:
                for j in rest:
                    A[i][j] -= f * A[piv][j]
        alive = rest
    return 1


def is_zero_mat(M):
    return all(v == 0 for row in M for v in row)


# ---------------------------------------------------------------------------------------------------------- main
def main():
    payload, rows_payload, out = sys.argv[1], sys.argv[2], sys.argv[3]
    obs_x, obs_y = arg("--x", "x2"), arg("--y", "kinetic_per_component")
    sdpa = arg("--sdpa", os.path.expanduser("~/mqm_su3/bin/sdpa_dd"))
    os.makedirs(out, exist_ok=True)
    rep = open(os.path.join(out, "kfr.log"), "a")

    def note(msg):
        log(msg)
        rep.write(f"[{time.time() - T0:8.1f} s] {msg}\n")
        rep.flush()

    sdp = {f[0]: f[2] for f in table(payload, "sdp") if len(f) >= 3}
    K, unit = int(sdp["variables"]), int(sdp["unit_key"])
    binfo = table(payload, "blocks")
    nb = len(binfo)
    lane = [0 if f[4] == "1" else int(f[5]) for f in binfo]
    n0 = [int(f[5]) if f[4] == "1" else 2 * int(f[5]) for f in binfo]
    names = [f"{f[2]} {f[3]}" for f in binfo]
    note(f"{payload}: {K} keys, unit {unit}, {nb} blocks")

    # ---- key growth 2g from the rows payload's coordinates (sector label, reduced count, ...), in key order
    growth = np.zeros(K, dtype=np.int64)
    at = 0
    for f in table(rows_payload, "coordinates"):
        lab, cnt = f[0], int(f[1])
        g = 0
        for tok in lab.split(","):
            if ":" in tok:
                nme, c = tok.split(":")
                g += 2 * int(c) if nme == "X" else int(c) if nme == "Pi" else 0
        growth[at:at + cnt] = g
        at += cnt
    if at != K:
        raise SystemExit(f"coordinates cover {at} keys, the payload has {K}")
    note(f"key growth 2g: {dict(zip(*np.unique(growth, return_counts=True)))}")

    resume = None
    if "--resume" in sys.argv and os.path.exists(os.path.join(out, "kfr_state.pkl")):
        resume = pickle.load(open(os.path.join(out, "kfr_state.pkl"), "rb"))
        note(f"resume from {out}/kfr_state.pkl ({resume.get('tag')}): {len(resume['blocks'])} blocks, {len(resume['cuts'])} cuts, {resume['stats']}")
    # ---- records, made real (as solve_step.cpp): phase classes / two lanes
    per = [[] for _ in range(nb)]
    for line in (section_lines(payload, "entries") if resume is None else []):
        f = line.split(b"\t")
        re_, im_ = qi(f[4].decode())
        per[int(f[0])].append((int(f[1]), int(f[2]), int(f[3]), re_, im_))
    blocks = []
    for b in range(nb):
        recs = per[b]
        n = n0[b]
        lo_, hi_, key_, val_ = [], [], [], []
        if lane[b]:
            nl = lane[b]
            for r, c, k, re_, im_ in recs:
                lo, hi = min(r, c), max(r, c)
                blohi = im_ if r == lo else -im_
                for (a, cc, v) in ((lo, hi, re_), (lo + nl, hi + nl, re_)) + (((lo, hi + nl, -blohi), (hi, lo + nl, blohi)) if lo != hi else ()):
                    if v:
                        lo_.append(min(a, cc)), hi_.append(max(a, cc)), key_.append(k), val_.append(v)
        else:
            adj = [[] for _ in range(n)]
            for r, c, k, re_, im_ in recs:
                if re_ and im_:
                    raise SystemExit(f"block {b}: an entry with both parts")
                if r != c:
                    fl = 1 if im_ else 0
                    adj[r].append((c, fl)), adj[c].append((r, fl))
                elif im_:
                    raise SystemExit(f"block {b}: imaginary diagonal")
            ph = [-1] * n
            for s in range(n):
                if ph[s] >= 0:
                    continue
                ph[s] = 0
                st = [s]
                while st:
                    x = st.pop()
                    for y, fl in adj[x]:
                        w = ph[x] ^ fl
                        if ph[y] < 0:
                            ph[y] = w
                            st.append(y)
                        elif ph[y] != w:
                            raise SystemExit(f"block {b}: phases not consistent")
            for r, c, k, re_, im_ in recs:
                v = re_ if ph[r] == ph[c] else (-im_ if ph[r] else im_)
                if v:
                    lo_.append(min(r, c)), hi_.append(max(r, c)), key_.append(k), val_.append(v)
        blocks.append(Block(b, n, names[b], lo_, hi_, key_, val_))
    del per
    if resume is not None:
        blocks = [Block(b, n, label, lo, hi, key, val) for (b, n, label, lo, hi, key, val) in resume["blocks"]]
    note(f"blocks made real: {sum(len(B.lo) for B in blocks)} records, rows {sum(B.n for B in blocks)}")

    # ---- equalities (exact, sparse) and the observables
    eq = {}
    for f in table(payload, "equalities"):
        eq.setdefault(int(f[0]), {})[int(f[1])] = qi(f[2])[0]
    E_rows = [eq[r] for r in sorted(eq)]
    obs = {}
    for f in table(payload, "observables"):
        obs.setdefault(f[0], {})[int(f[1])] = qi(f[2])[0]
    cx, cy = obs[obs_x], obs[obs_y]
    note(f"{len(E_rows)} equality rows; observables {obs_x} ({len(cx)} keys), {obs_y} ({len(cy)} keys)")

    # ---- the affine space mod p: rows of E plus the unit row; N (K x f) homogeneous null space, y0 a particular point
    nullbin = arg("--nullmodp", None)
    free_keys = []  # the free keys of the affine space's echelon form (nullmodp), in N's column order

    def affine_ext(rows):
        """the same by the FLINT helper nullmodp (dense nmod_mat_rref, threaded): for levels where the dense matrix
        cannot be built through python-flint"""
        tri = []
        for i, r in enumerate(rows):
            for k, v in r.items():
                tri.append((i, k, modp(v)))
        m = len(rows)
        tri.append((m, unit, 1)); tri.append((m, K, 1))  # the unit row, its right-hand side in column K
        a = np.array(tri, dtype=np.int64)
        fin, fout = os.path.join(out, "affine.in"), os.path.join(out, "affine.out")
        with open(fin, "wb") as w:
            np.array([m + 1, K + 1, P, len(a)], dtype=np.int64).tofile(w)
            a.tofile(w)
        r = subprocess.run([nullbin, fin, fout, arg("--threads", "8")], capture_output=True, text=True)
        note("  nullmodp: " + r.stderr.strip().replace("\n", "; "))
        if r.returncode:
            raise SystemExit("nullmodp failed")
        with open(fout, "rb") as f:
            rk, nf = np.fromfile(f, dtype=np.int64, count=2)
            piv = np.fromfile(f, dtype=np.int64, count=rk)
            frc = np.fromfile(f, dtype=np.int64, count=nf)
            X = np.fromfile(f, dtype=np.uint64, count=rk * nf).reshape(rk, nf).astype(np.int64)
        os.remove(fin); os.remove(fout)
        if K in set(piv.tolist()):
            raise SystemExit("inconsistent equalities")
        rhs_at = int(np.nonzero(frc == K)[0][0])
        free = [int(c) for c in frc if c != K]
        free_keys[:] = free
        fcols = [j for j in range(nf) if frc[j] != K]
        N = np.zeros((K, len(free)), dtype=np.int64)
        N[free, np.arange(len(free))] = 1
        N[piv, :] = (-X[:, fcols]) % P
        y0 = np.zeros(K, dtype=np.int64)
        y0[piv] = X[:, rhs_at] % P
        return N, y0, int(rk)

    def affine(rows):
        if nullbin:
            return affine_ext(rows)
        A = np.zeros((len(rows) + 1, K), dtype=np.int64)
        for i, r in enumerate(rows):
            for k, v in r.items():
                A[i, k] = modp(v)
        A[len(rows), unit] = 1
        R, rk = nm(A).rref()
        R = to_np(R)[:rk]
        piv = [int(np.nonzero(R[i])[0][0]) for i in range(rk)]
        free = [k for k in range(K) if k not in set(piv)]
        N = np.zeros((K, len(free)), dtype=np.int64)
        for j, k in enumerate(free):
            N[k, j] = 1
        for i, pk in enumerate(piv):
            N[pk, :] = (-R[i, free]) % P
        y0 = np.zeros(K, dtype=np.int64)
        # particular solution: free keys 0; pivots from the RREF with right-hand side e_unit
        rhs = np.zeros(len(rows) + 1, dtype=np.int64); rhs[-1] = 1
        Ab = np.hstack([A, rhs[:, None]])
        Rb, rkb = nm(Ab).rref()
        Rb = to_np(Rb)[:rkb]
        for i in range(rkb):
            pk = int(np.nonzero(Rb[i])[0][0])
            if pk == K:
                raise SystemExit("inconsistent equalities")
            y0[pk] = Rb[i, K]
        return N, y0, rk

    cuts = []  # keys fixed to 0 (lineality cuts)

    def build():
        rows = E_rows + [{k: Fraction(1)} for k in cuts]
        N, y0, rk = affine(rows)
        return N, y0

    def add_cuts(N, y0, keys):
        """the affine space with y_k = 0 added for `keys`: z = z0 + B w with N[keys] z = -y0[keys]"""
        C = N[keys, :]
        A = np.hstack([C, ((-y0[keys]) % P)[:, None]])
        Rr, rk = nm(A).rref()
        Rr = to_np(Rr)[:rk]
        f = N.shape[1]
        z0 = np.zeros(f, dtype=np.int64)
        for i in range(rk):
            pc = int(np.nonzero(Rr[i])[0][0])
            if pc == f:
                raise SystemExit("cuts inconsistent with the affine space")
            z0[pc] = Rr[i, f]
        B, _ = nullspace_rows(C)
        y0n = (y0 + matmul_mod(N, z0[:, None])[:, 0]) % P
        return matmul_mod(N, B.T.copy()), y0n

    t = time.time()
    N, y0 = build()
    note(f"affine space mod p: {N.shape[1]} free directions ({time.time() - t:.1f} s)")

    def rand_point():
        z = np.array([RNG.randrange(P) for _ in range(N.shape[1])], dtype=np.int64)
        return (y0 + matmul_mod(N, z[:, None])[:, 0]) % P

    def key_functionals_on_z(lst):
        """functionals over keys (list of dicts key -> residue) -> rows over z (len x f), mod p"""
        Fm = np.zeros((len(lst), K), dtype=np.int64)
        for i, d in enumerate(lst):
            for k, v in d.items():
                Fm[i, k] = v
        return matmul_mod(Fm, N)

    stats = {"kernel_rows": 0, "lineality": 0, "recession": 0, "recession_rows": 0}

    # ---- common kernels
    def kernels(which):
        dropped = 0
        pts = [rand_point() for _ in range(4)]
        for B in which:
            if B.n == 0:
                continue
            Ms = [B.at(y) for y in pts[:3]]
            R, piv = nullspace_rows(np.vstack(Ms))
            if not piv:
                continue
            # check the kernel at a fourth point
            M4 = B.at(pts[3])
            if np.any(matmul_mod(M4, R.T.copy())):
                note(f"  block {B.b}: kernel not common at a fourth point; skipped")
                continue
            keep = [i for i in range(B.n) if i not in set(piv)]
            B.keep_rows(keep)
            dropped += len(piv)
        return dropped

    # ---- lineality
    def lineality():
        nonlocal N, y0
        f = N.shape[1]
        if f == 0:
            return 0
        # every block entry's homogeneous functional, in z: rows (sum_records vp * N[key]) per entry; stacked via a
        # random sketch of 2f + 8 rows (CountSketch over entries), then the null space
        m = 2 * f + 8
        S = np.zeros((m, K), dtype=np.int64)
        for B in blocks:
            if B.n == 0 or not len(B.lo):
                continue
            ent = B.lo * B.n + B.hi
            h = NPRNG.integers(0, m, size=B.n * B.n, dtype=np.int64)
            s = NPRNG.integers(1, P, size=B.n * B.n, dtype=np.int64)
            np.add.at(S, (h[ent], B.key), (B.vp * s[ent]) % P)
            S %= P
        Z = matmul_mod(S, N)
        R, piv = nullspace_rows(Z)
        if not piv:
            return 0
        # observables along them
        oc = key_functionals_on_z([{k: modp(v) for k, v in cx.items()}, {k: modp(v) for k, v in cy.items()}])
        along = matmul_mod(oc, R.T.copy())
        if np.any(along):
            note("  WARNING: an observable moves along a lineality direction: the support is unbounded there")
        if free_keys and len(free_keys) == N.shape[1]:
            # the cuts at free keys of the affine space's echelon form (N is the identity on them): each cut drops
            # a variable, and the high-precision map of the rows without cuts (kaffine.py) stays valid
            RR, rk = nm(R).rref()
            RR = to_np(RR)[:rk]
            cols = [int(np.nonzero(RR[i])[0][0]) for i in range(rk)]
            new = [free_keys[j] for j in cols]
            keep = [j for j in range(N.shape[1]) if j not in set(cols)]
            N = N[:, keep]
            free_keys[:] = [free_keys[j] for j in keep]
            cuts.extend(new)
            return len(new)
        D = matmul_mod(N, R.T.copy()).T.copy()  # lineality directions in key space (l x K)
        RR, rk = nm(D).rref()
        RR = to_np(RR)[:rk]
        new = [int(np.nonzero(RR[i])[0][0]) for i in range(rk)]
        cuts.extend(new)
        N, y0 = add_cuts(N, y0, new)
        free_keys[:] = []
        return len(new)

    # ---- one graded recession probe at growth >= G
    probe_no = [0]
    seen_none = set()  # (support, dim) of subspaces already probed without a direction (cleared at each acceptance)

    def probe(G, allowed):
        """returns an exact direction (dict key -> Fraction) or None"""
        f = N.shape[1]
        # d_k = 0 outside the allowed keys: those rows of N; the observables
        Cz = np.vstack([N[~allowed], key_functionals_on_z([{k: modp(v) for k, v in cx.items()}, {k: modp(v) for k, v in cy.items()}])])
        Cz = Cz[np.any(Cz, axis=1)]
        R, piv = nullspace_rows(Cz)  # V in z coordinates: rows of R span V (k x f)
        if R.shape[0] == 0:
            return None, "empty"
        # propagate: rows whose diagonal vanishes on V
        exact_conds = []  # exact key functionals (dicts key -> Fraction) imposed by zero diagonals
        zero_rows = set()
        while True:
            Vk = matmul_mod(N, R.T.copy())  # K x v: the basis in key space
            inV = np.any(Vk != 0, axis=1)  # keys where some vector of V is nonzero: only their records matter on V
            new = []
            for B in blocks:
                if B.n == 0 or not len(B.lo):
                    continue
                if not inV[B.key].any():
                    continue
                dsel = B.lo == B.hi
                # diagonal entries as functionals on V: sum vp * Vk[key]
                Dg = np.zeros((B.n, Vk.shape[1]), dtype=np.int64)
                np.add.at(Dg, B.lo[dsel], (B.vp[dsel][:, None] * Vk[B.key[dsel]]) % P)
                Dg %= P
                for i in np.nonzero(~np.any(Dg, axis=1))[0].tolist():
                    if (B.b, i) in zero_rows:
                        continue
                    if True:
                        # does the row touch V at all?
                        sel = B.row_records(i)
                        sel = sel[inV[B.key[sel]]]
                        if len(sel) == 0:
                            zero_rows.add((B.b, i))
                            continue
                        zero_rows.add((B.b, i))
                        ents = {}
                        for t in sel:
                            j = int(B.hi[t]) if int(B.lo[t]) == i else int(B.lo[t])
                            ents.setdefault(j, {})
                            ents[j][int(B.key[t])] = ents[j].get(int(B.key[t]), 0) + B.val[t]
                        for j, fn in ents.items():
                            fn = {k: v for k, v in fn.items() if v}
                            if fn:
                                new.append(fn)
            if not new:
                break
            exact_conds += new
            # restrict V: alpha with (conditions) Vk alpha = 0, built sparsely in chunks (a dense conditions x keys
            # matrix took tens of GB at SU(3) L11)
            ci, ck, cv = [], [], []
            for c_, fn in enumerate(new):
                for k, v_ in fn.items():
                    ci.append(c_), ck.append(k), cv.append(modp(v_))
            ci, ck, cv = np.array(ci, dtype=np.int64), np.array(ck, dtype=np.int64), np.array(cv, dtype=np.int64)
            A = np.zeros((len(new), Vk.shape[1]), dtype=np.int64)
            for c0 in range(0, len(ci), 200000):
                sl = slice(c0, c0 + 200000)
                np.add.at(A, ci[sl], (cv[sl][:, None] * Vk[ck[sl]]) % P)
                A %= P
            Ra, _ = nullspace_rows(A)
            if Ra.shape[0] == 0:
                return None, f"conditions leave nothing ({len(exact_conds)} conditions)"
            R = matmul_mod(Ra, R)
            Rr, rk = nm(R).rref()
            R = to_np(Rr)[:rk]
        v = R.shape[0]
        Vk = matmul_mod(N, R.T.copy())
        support = [k for k in range(K) if np.any(Vk[k])]
        # the exact subspace on the support: E restricted, conditions, observables, d_k = 0 for cut keys
        sset = set(support)
        rows = []
        for r in E_rows:
            if any(k in sset for k in r):
                rows.append({k: vv for k, vv in r.items() if k in sset})
        rows += [{k: vv for k, vv in fn.items() if k in sset} for fn in exact_conds]
        rows += [{k: vv for k, vv in cx.items() if k in sset}, {k: vv for k, vv in cy.items() if k in sset}]
        rows += [{k: Fraction(1)} for k in cuts if k in sset]
        if unit in sset:
            rows.append({unit: Fraction(1)})
        rows = [r for r in rows if r]
        col = {k: i for i, k in enumerate(support)}
        dens = []
        A = flint.fmpq_mat(len(rows), len(support))
        for i, r in enumerate(rows):
            for k, vv in r.items():
                A[i, col[k]] = flint.fmpq(vv.numerator, vv.denominator)
        # null space over Q: clear denominators row by row, fmpz nullspace
        Ai = flint.fmpz_mat(len(rows), len(support))
        for i, r in enumerate(rows):
            den = 1
            for vv in r.values():
                den = _lcm(den, vv.denominator)
            for k, vv in r.items():
                Ai[i, col[k]] = int(vv * den)
        sig = hash(np.ascontiguousarray(R).tobytes())  # the subspace's canonical (reduced echelon) basis mod p
        if sig in seen_none:
            return None, f"{v}-dim, support {len(support)}: the same subspace as a probe above (none)"
        sarr = np.array(support, dtype=np.int64)
        colmap = -np.ones(K, dtype=np.int64)
        colmap[sarr] = np.arange(len(support))
        exact_max = int(arg("--exact-support", "2500"))
        if len(support) <= exact_max:
            # ---- exact basis (FLINT: reduced echelon form, primitive integer vectors) and EXACT images F_b(d_t), as the
            # engine (a float basis cancels catastrophically: SU(3) L10 at 2g >= 14 the support's rows have singular
            # values down to 4e-10, and a numerical basis misses the direction)
            vecs = nullspace_q(Ai)
            if len(vecs) != v:
                note(f"  probe 2g >= {G}: the exact subspace has dimension {len(vecs)}, mod p {v} (support {len(support)}): skipped")
                return None, "dimension mismatch"
            S_t = [max(abs(x) for x in vec_) for vec_ in vecs]  # each vector scaled to max |entry| 1
            Bi = np.empty((len(support), v), dtype=object)
            for j, vec_ in enumerate(vecs):
                Bi[:, j] = vec_
            basis = [{support[i]: Fraction(x, S_t[j]) for i, x in enumerate(vec_) if x} for j, vec_ in enumerate(vecs)]
            mats = []  # per block: (B, live rows, float matrices v x n x n from EXACT images)
            for B in blocks:
                if B.n == 0 or not len(B.lo):
                    continue
                m = np.nonzero(colmap[B.key] >= 0)[0]
                if not len(m):
                    continue
                Pm = np.zeros((B.n, B.n, v), dtype=np.int64)
                np.add.at(Pm, (B.lo[m], B.hi[m]), (B.vp[m][:, None] * Vk[B.key[m]]) % P)
                mask = np.any(Pm % P != 0, axis=2)
                mask = mask | mask.T
                del Pm
                if not mask.any():
                    continue
                DB = 1
                for q in B.val[m]:
                    DB = _lcm(DB, q.denominator)
                Img = np.zeros((B.n, B.n, v), dtype=object)
                for c0 in range(0, len(m), 20000):  # chunks: the products are big integers (memory, SU(3) L11 77 GB)
                    mc = m[c0:c0 + 20000]
                    w = np.array([int(q * DB) for q in B.val[mc]], dtype=object)
                    contrib = w[:, None] * Bi[colmap[B.key[mc]]]
                    np.add.at(Img, (B.lo[mc], B.hi[mc]), contrib)
                    off = B.lo[mc] != B.hi[mc]
                    np.add.at(Img, (B.hi[mc][off], B.lo[mc][off]), contrib[off])
                    del contrib, w
                live = np.nonzero(mask.any(axis=1))[0]
                Mf = np.zeros((v, len(live), len(live)))
                for a, ra in enumerate(live):
                    for c, rc in enumerate(live):
                        if mask[ra, rc]:
                            for t in range(v):
                                x = Img[ra, rc, t]
                                if x:
                                    Mf[t, a, c] = ffloat(Fraction(int(x), DB * S_t[t]))
                del Img
                mats.append((B, [int(i) for i in live], Mf))
            if not mats:
                return None, f"{v}-dim, support {len(support)}, no block"
            probe_no[0] += 1
            d = run_probe(G, basis, mats, out, sdpa, probe_no[0], note)
            if d is None:
                seen_none.add(sig)
            return d, f"{v}-dim (exact basis), support {len(support)}, {len(mats)} blocks"
        # ---- large support: the decision on a numerical orthonormal basis (the engine's general probe does the same)
        Cf = np.zeros((len(rows), len(support)))
        for i, r in enumerate(rows):
            mx = max(abs(vv) for vv in r.values())
            for k, vv in r.items():
                Cf[i, col[k]] = ffloat(vv / mx)
        _, sv, Vt = np.linalg.svd(Cf, full_matrices=True)
        rk_num = len(support) - v
        Bn = Vt[rk_num:].T  # |S| x v
        gap = (sv[rk_num - 1] if rk_num >= 1 and rk_num - 1 < len(sv) else float("nan"),
               sv[rk_num] if rk_num < len(sv) else 0.0)
        mats_f = []
        for B in blocks:
            if B.n == 0 or not len(B.lo):
                continue
            m = colmap[B.key] >= 0
            if not m.any():
                continue
            Pm = np.zeros((B.n, B.n, v), dtype=np.int64)
            np.add.at(Pm, (B.lo[m], B.hi[m]), (B.vp[m][:, None] * Vk[B.key[m]]) % P)
            mask = np.any(Pm % P != 0, axis=2)
            mask = mask | mask.T
            if not mask.any():
                continue
            Fb = np.zeros((B.n, B.n, v))
            contrib = B.vf[m][:, None] * Bn[colmap[B.key[m]]]
            np.add.at(Fb, (B.lo[m], B.hi[m]), contrib)
            off = B.lo[m] != B.hi[m]
            np.add.at(Fb, (B.hi[m][off], B.lo[m][off]), contrib[off])
            Fb[~mask] = 0.0
            live = np.nonzero(mask.any(axis=1))[0]
            mats_f.append(np.transpose(Fb[np.ix_(live, live)], (2, 0, 1)))
        if not mats_f:
            return None, f"{v}-dim (numerical), no block"
        probe_no[0] += 1
        phase, value, x = sdpa_probe(mats_f, os.path.join(out, f"probe{probe_no[0]}_num.dat-s"), sdpa)
        note(f"  probe {probe_no[0]} (numerical basis): {v} variables, support {len(support)}, {len(mats_f)} blocks, "
             f"singular values around the null space {gap[0]:.2e} | {gap[1]:.2e}; {phase}, value {value:.6e}")
        if value is None or value < 1e-3:
            seen_none.add(sig)
            return None, f"{v}-dim, support {len(support)}, {len(mats_f)} blocks, numerical value {value}"
        note(f"  probe {probe_no[0]}: a direction on the numerical basis with support {len(support)} > --exact-support "
             f"{exact_max}: not extracted (raise --exact-support)")
        return None, "numerical direction not extracted"

    def save_state(tag):
        tmp = os.path.join(out, "kfr_state.pkl.tmp")
        with open(tmp, "wb") as w:
            pickle.dump({"K": K, "unit": unit, "E_rows": E_rows, "cuts": list(cuts), "cx": cx, "cy": cy, "obs_x": obs_x,
                         "obs_y": obs_y, "stats": dict(stats), "tag": tag, "free_keys": list(free_keys),
                         "blocks": [(B.b, B.n, B.label, B.lo, B.hi, B.key, B.val) for B in blocks if B.n]}, w)
        os.replace(tmp, os.path.join(out, "kfr_state.pkl"))
        note(f"  state saved ({tag})")

    # ---- the reduce loop
    if resume is not None:
        # the cuts again (free keys of the echelon form: their columns dropped), then the probes from the top
        rc = list(resume["cuts"])
        if free_keys and all(k in set(free_keys) for k in rc):
            keep = [j for j, k in enumerate(free_keys) if k not in set(rc)]
            N = N[:, keep]
            free_keys[:] = [free_keys[j] for j in keep]
        else:
            N, y0 = add_cuts(N, y0, rc)
            free_keys[:] = []
        cuts.extend(rc)
        stats.update(resume["stats"])
        note(f"resumed: {N.shape[1]} free directions, {sum(B.n for B in blocks)} rows in {len(blocks)} blocks")
    else:
        t = time.time()
        k0 = kernels(blocks)
        stats["kernel_rows"] += k0
        note(f"common kernels: {k0} rows ({time.time() - t:.1f} s)")
        t = time.time()
        l0 = lineality()
        stats["lineality"] += l0
        note(f"lineality: {l0} ({time.time() - t:.1f} s); free directions now {N.shape[1]}")
        save_state("kernels and lineality")
    grades = sorted(set(int(g) for g in growth), reverse=True)
    if arg("--grades", None):
        grades = [int(g) for g in arg("--grades", None).split(",")]
    gi = 0
    while gi < len(grades):
        G = grades[gi]
        allowed = growth >= G
        t = time.time()
        d, why = probe(G, allowed)
        if d is None:
            note(f"probe 2g >= {G}: none ({why}, {time.time() - t:.1f} s)")
            gi += 1
            continue
        rows = 0
        changed = []
        for B in blocks:
            if B.n == 0:
                continue
            M = B.exact_at(d)
            if is_zero_mat(M):
                continue
            n = B.n
            S = [i for i in range(n) if M[i][i] != 0]  # PSD: the other rows of M vanish
            MS = [[M[i][j] for j in S] for i in S]
            Mi_den = 1
            for row in MS:
                for v in row:
                    if v:
                        Mi_den = _lcm(Mi_den, v.denominator)
            Mi = flint.fmpz_mat(len(S), len(S), [int(v * Mi_den) for row in MS for v in row])
            vecs = nullspace_q(Mi)  # the kernel of the S x S part (primitive integer vectors over S)
            if len(vecs) > 0:
                # LLL: short integer vectors, so the projected entries stay small (large combinations cancel and
                # amplify the numerical map's error in kexport: SU(3) L10 entries of 10^18 moved x2 min by 2%)
                Lm = flint.fmpz_mat(len(vecs), len(S), [x for vec_ in vecs for x in vec_]).lll()
                vecs = [[int(Lm[i, j]) for j in range(len(S))] for i in range(len(vecs))]
            rows += len(S) - len(vecs)
            B.project(S, vecs)
            changed.append(B)
        stats["recession"] += 1
        stats["recession_rows"] += rows
        seen_none.clear()
        note(f"probe 2g >= {G}: direction accepted ({why}), {len(d)} keys, {rows} rows projected ({time.time() - t:.1f} s)")
        k1 = kernels(changed)  # cuts leave the blocks' images unchanged: only projected blocks can gain kernels
        l1 = lineality()
        stats["kernel_rows"] += k1
        stats["lineality"] += l1
        note(f"  then: {k1} kernel rows, {l1} lineality; free directions {N.shape[1]}; "
             f"totals {stats}")
        save_state(f"after direction {stats['recession']}")
        gi = 0  # restart from the top grade
    note(f"done: {stats}; {N.shape[1]} free directions, {sum(1 for B in blocks if B.n)} blocks, "
         f"{sum(B.n for B in blocks)} rows")
    save_state("final")


def sdpa_probe(blocks_f, path, sdpa):
    """max sum_b tr B_b(x) s.t. B_b(x) = sum_t x_t F_bt >= 0 (each block row-scaled by its diagonal magnitudes),
    sum_b tr B_b(x) <= 1, by SDPA-DD: (phase, value, x)"""
    v = blocks_f[0].shape[0]
    sc = []
    tau = np.zeros(v)
    for Mf in blocks_f:
        dmax = np.abs(np.einsum("tii->ti", Mf)).max(axis=0)
        dmax[dmax == 0] = 1.0
        Dg = 1.0 / np.sqrt(dmax)
        Mf = Mf * Dg[None, :, None] * Dg[None, None, :]
        sc.append(Mf)
        tau += np.einsum("tii->t", Mf)
    with open(path, "w") as w:
        sizes = [Mf.shape[1] for Mf in sc]
        w.write(f'"kfr probe"\n{v}\n{len(sizes) + 1}\n{" ".join(map(str, sizes))} -1\n')
        w.write(" ".join(f"{-float(x):.17g}" for x in tau) + "\n")
        for bi, Mf in enumerate(sc, start=1):
            n = Mf.shape[1]
            iu = np.triu_indices(n)
            for t in range(v):
                vals = Mf[t][iu]
                nz = np.nonzero(vals)[0]
                w.write("".join(f"{t + 1} {bi} {iu[0][q] + 1} {iu[1][q] + 1} {float(vals[q]):.17g}\n" for q in nz))
        lb = len(sizes) + 1
        w.write(f"0 {lb} 1 1 -1\n")
        for t in range(v):
            if tau[t]:
                w.write(f"{t + 1} {lb} 1 1 {-float(tau[t]):.17g}\n")
    res, prm = path[:-6] + ".out", path[:-6] + ".param"
    with open(prm, "w") as w:
        w.write("200 unsigned int maxIteration\n1.0e-15 double 0.0 < epsilonStar\n1.0e2 double 0.0 < lambdaStar\n"
                "2.0 double 1.0 < omegaStar\n-1.0e5 double lowerBound\n1.0e5 double upperBound\n"
                "0.1 double 0.0 <= betaStar < 1.0\n0.3 double 0.0 <= betaBar < 1.0, betaStar <= betaBar\n"
                "0.9 double 0.0 < gammaStar < 1.0\n1.0e-15 double 0.0 < epsilonDash\n")
    subprocess.run([sdpa, "-ds", path, "-o", res, "-p", prm], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    try:
        txt = open(res).read()
        xs = txt.split("xVec =")[1].split("}")[0].replace("{", "").replace("\n", "").split(",")
        x = np.array([float(q) for q in xs if q.strip()])
        obj = float(txt.split("objValPrimal =")[1].split()[0])
        phase = txt.split("phase.value =")[1].split()[0]
        return phase, -obj, x
    except Exception:
        return "unreadable", None, None


def exact_rows(B, live, i, basis):
    """row live[i] of block B over the basis (exact): one list per basis vector, over the live columns"""
    pos = {r: c for c, r in enumerate(live)}
    row = live[i]
    out = [[Fraction(0)] * len(live) for _ in basis]
    for t_ in B.row_records(row):
        a, c, key, val = int(B.lo[t_]), int(B.hi[t_]), int(B.key[t_]), B.val[t_]
        other = c if a == row else a
        j = pos.get(other)
        if j is None:
            continue
        for t, bv in enumerate(basis):
            x = bv.get(key)
            if x:
                out[t][j] += val * x
    return out


def run_probe(G, basis, mats, out, sdpa, no, note):
    """the probe SDP by SDPA-DD over the basis vectors (float matrices from exact images); the direction rounded in the
    optimal face's exact basis (zero rows' exact entries recomputed from the records) and checked exactly"""
    v = len(basis)
    for rnd in range(3):
        blocks_f = [Mf for (B, live, Mf) in mats]
        phase, value, x = sdpa_probe(blocks_f, os.path.join(out, f"probe{no}_{rnd}.dat-s"), sdpa)
        if value is None:
            note(f"  probe {no}: cannot read the SDPA output")
            return None
        note(f"  probe {no} round {rnd}: {v} variables, {len(mats)} blocks, {phase}, value {value:.6e}")
        if value < 1e-6:
            return None
        # the face: rows whose diagonal vanishes at x (in the row-scaled matrices, as the probe saw them)
        conds = []
        for (B, live, Mf) in mats:
            dmax = np.abs(np.einsum("tii->ti", Mf)).max(axis=0)
            dmax[dmax == 0] = 1.0
            X = np.einsum("t,tij->ij", x, Mf) / np.sqrt(np.outer(dmax, dmax))
            dg = np.diag(X)
            top = max(dg.max(), 1e-300)
            for i in range(len(live)):
                if dg[i] <= 1e-7 * top:
                    rows_ = exact_rows(B, live, i, basis)
                    for j in range(len(live)):
                        r = [rows_[t][j] for t in range(v)]
                        if any(r):
                            conds.append(r)
        if conds:
            A = flint.fmpz_mat(len(conds), v)
            for r, row in enumerate(conds):
                den = 1
                for q in row:
                    den = _lcm(den, q.denominator)
                for t, q in enumerate(row):
                    A[r, t] = int(q * den)
            vecs = nullspace_q(A)
            k = len(vecs)
            F = np.array([[vecs[j][t] for j in range(k)] for t in range(v)], dtype=object).reshape(v, k)
        else:
            k = v
            F = np.array([[1 if i == j else 0 for j in range(v)] for i in range(v)], dtype=object)
        if k == 0:
            note(f"  probe {no}: the face is empty")
            return None
        cmax = [max(abs(int(F[t, j])) for t in range(v)) or 1 for j in range(k)]
        Ff = np.array([[ffloat(Fraction(int(F[t, j]), cmax[j])) for j in range(k)] for t in range(v)])
        beta, *_ = np.linalg.lstsq(Ff, x, rcond=None)
        beta = beta / np.abs(beta).max()
        coeffs = [Fraction(float(b)).limit_denominator(10 ** 6) for b in beta]
        alpha = [sum(Fraction(int(F[t, j]), cmax[j]) * coeffs[j] for j in range(k)) for t in range(v)]
        d = {}
        for t in range(v):
            if alpha[t]:
                for key, val in basis[t].items():
                    d[key] = d.get(key, Fraction(0)) + alpha[t] * val
        d = {k_: q for k_, q in d.items() if q}
        ok, nonzero = True, False
        for B, live, Mf in mats:
            M = B.exact_at(d)
            if not is_zero_mat(M):
                nonzero = True
                if not exact_psd(M):
                    ok = False
                    break
        if ok and nonzero:
            return d
        note(f"  probe {no} round {rnd}: rounded direction not exactly PSD ({'not PSD' if not ok else 'zero'}); "
             f"probing inside the face ({k} dims)")
        keys_ = set().union(*basis)
        basis = [{key: sum(Fraction(int(F[t, j]), cmax[j]) * basis[t].get(key, 0) for t in range(v)) for key in keys_} for j in range(k)]
        basis = [{kk: q for kk, q in b_.items() if q} for b_ in basis]
        mats = [(B, live, np.einsum("tk,tij->kij", Ff, Mf)) for (B, live, Mf) in mats]
        mats = [(B, live, Mf) for (B, live, Mf) in mats if np.abs(Mf).max() > 0]
        v = k
        if not mats:
            return None
    return None

if __name__ == "__main__":
    main()
