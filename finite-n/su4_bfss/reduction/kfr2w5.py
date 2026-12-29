#!/usr/bin/env python3
# kfr2w5.py (2026-12-02) = kfr2w4.py + the propagate step's blocks in threads (--propagate-threads)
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

kfr2 (2026-11-28): the same reductions with the records held compactly. kfr.py kept every record as Python
objects (a tuple and two Fractions while parsing, then an object array of Fractions): ~250 bytes a record, and SU(3)
L12's payload has 3.4e9 records (90 GB of text; cluster B 618118 reached 354 GB at 40 % of the parse). Here the entries
are converted by the C helper kentries (int16 block/row/col, int32 key, the value as a reduced int64 fraction; complex
values and values beyond int64 as text on the side), each block holds int32 lo/hi/key, int64 num/den (den = 0: the
value is big[num], a Fraction) and the mod-p and float images (vectorized), ~44 bytes a record; exact Fractions are
made only for the records an exact step touches. Same order of records, same random draws, same decisions as kfr.py.
v3 (2026-11-29, --kimg LIB): the probes' exact and float images in C (elim/kimg.c through ctypes, blocks in threads);
the exact null space of a probe from the mod-p rank profile and one exact square solve (nullspace_sparse); the exact
PSD test in integers on the nonzero rows; a subspace probed before recognized before its exact rows are built; vp in
int32, vf made on demand: 32 bytes a record.
The state (format 2) keeps the compact arrays; E_rows go to kfr_erows.pkl once (kexport_hp reads either format).

usage: kfr2.py PREPARE_PAYLOAD ROWS_PAYLOAD OUTDIR --kentries BIN [--entries PREFIX] [--x x2] [--y kinetic_per_component]
       [--sdpa SDPA_DD] [--threads T] [--grades 24,22,...] [--nullmodp BIN] [--resume]
v19 (2026-11-29, --khp LIB): the probes on supports beyond --exact-support by libkhp (elim/khp.c): the basis to
--hp-bits bits (default 1024; LU at --hp-prec bits, default 384, doubled as needed), exact images of it, SDPA-DD, the
face by another probe, one exact vector of V by Dixon lifting, run_probe's exact acceptance. Without --khp the
float64 route stays and its verdicts are listed as NOT DECIDED at the end (as the probes skipped by --num-max-vars).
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
NPRNG2 = np.random.default_rng(20261129)  # kfr2's own draws: kfr.py's streams (RNG, NPRNG) see the same calls as before
P2 = 2147483629  # a second prime, for kfr2's checks

_KIMG = [None, False]
TIM = {}  # v4 --timing: seconds by step, printed at the end
KTOT = [0]  # the number of keys (for flag arrays outside main)
_KFL = [None, False]


def kflint_lib():
    """libkflint.so (elim/kflint.c) through ctypes, or None (--kflint PATH not given): FLINT's Dixon solve, all columns"""
    if _KFL[1]:
        return _KFL[0]
    _KFL[1] = True
    path = arg("--kflint", None)
    if path:
        import ctypes
        L = ctypes.CDLL(path)
        L.kflint_solve.restype, L.kflint_solve.argtypes = ctypes.c_void_p, [ctypes.c_char_p, ctypes.c_int64]
        L.kflint_free.restype, L.kflint_free.argtypes = None, [ctypes.c_void_p]
        if hasattr(L, "kflint_pd"):
            vp_, i64 = ctypes.c_void_p, ctypes.c_int64
            L.kflint_dball_new.restype, L.kflint_dball_new.argtypes = vp_, [ctypes.c_char_p, i64]
            L.kflint_dball_free.restype, L.kflint_dball_free.argtypes = None, [vp_]
            L.kflint_pd.restype = ctypes.c_int
            L.kflint_pd.argtypes = [vp_, i64, i64, vp_, vp_, vp_, vp_, vp_, i64, ctypes.c_char_p, vp_, vp_, i64]
        _KFL[0] = L
    return _KFL[0]


def rss_gb():
    """resident memory now and at its peak, GB"""
    import resource
    try:
        now = int(open("/proc/self/statm").read().split()[1]) * os.sysconf("SC_PAGE_SIZE") / 2 ** 30
    except Exception:
        now = float("nan")
    return now, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20


def tick(label, t0):
    TIM[label] = TIM.get(label, 0.0) + time.time() - t0
    return time.time()


def kimg_lib():
    """libkimg.so (elim/kimg.c) through ctypes, or None (--kimg PATH not given): the exact and float images in C"""
    if _KIMG[1]:
        return _KIMG[0]
    _KIMG[1] = True
    path = arg("--kimg", None)
    if path:
        import ctypes
        L = ctypes.CDLL(path)
        vp_, i64 = ctypes.c_void_p, ctypes.c_int64
        L.kimg_basis.restype, L.kimg_basis.argtypes = vp_, [ctypes.c_char_p]
        L.kimg_basis_free.restype, L.kimg_basis_free.argtypes = None, [vp_]
        L.kimg_count.restype, L.kimg_count.argtypes = i64, [i64, vp_, vp_]
        L.kimg_block.restype = ctypes.c_int
        L.kimg_block.argtypes = [vp_, i64, i64, vp_, vp_, vp_, vp_, vp_, vp_, i64, ctypes.c_char_p, vp_, ctypes.POINTER(i64)]
        L.kimg_fblock.restype = ctypes.c_int
        L.kimg_fblock.argtypes = [i64, i64, i64, vp_, vp_, vp_, vp_, vp_, vp_, vp_, vp_, i64, vp_, vp_]
        L.kimg_project.restype = vp_
        L.kimg_project.argtypes = [i64, vp_, vp_, vp_, vp_, vp_, i64, ctypes.c_char_p, vp_, vp_, i64, i64, i64, vp_]
        L.kimg_projectz.restype = vp_
        L.kimg_projectz.argtypes = [i64, vp_, vp_, vp_, vp_, vp_, i64, ctypes.c_char_p, vp_, vp_, i64, i64, i64, ctypes.c_char_p]
        L.kimg_project_n.restype, L.kimg_project_n.argtypes = i64, [vp_]
        L.kimg_project_nbig.restype, L.kimg_project_nbig.argtypes = i64, [vp_]
        L.kimg_project_big.restype, L.kimg_project_big.argtypes = ctypes.c_char_p, [vp_]
        L.kimg_project_get.restype, L.kimg_project_get.argtypes = None, [vp_, vp_, vp_, vp_, vp_, vp_]
        L.kimg_project_free.restype, L.kimg_project_free.argtypes = None, [vp_]
        L.kimg_at.restype, L.kimg_at.argtypes = None, [i64, vp_, vp_, vp_, vp_, i64, vp_, i64, vp_]
        L.kimg_sketch.restype, L.kimg_sketch.argtypes = None, [i64, vp_, vp_, vp_, vp_, i64, vp_, vp_, i64, i64, vp_]
        L.kimg_any.restype, L.kimg_any.argtypes = i64, [i64, vp_, vp_]
        L.kimg_rowhit.restype, L.kimg_rowhit.argtypes = i64, [i64, vp_, vp_, vp_, vp_, vp_]
        L.kimg_cond_sketch.restype = None
        L.kimg_cond_sketch.argtypes = [i64, vp_, vp_, vp_, vp_, i64, vp_, vp_, vp_, vp_, vp_, i64, vp_]
        L.kimg_gacc_new.restype, L.kimg_gacc_new.argtypes = vp_, [i64, i64]
        L.kimg_gacc_free.restype, L.kimg_gacc_free.argtypes = None, [vp_]
        L.kimg_cond_exact.restype = ctypes.c_int
        L.kimg_cond_exact.argtypes = [vp_, i64, vp_, vp_, vp_, vp_, vp_, i64, ctypes.c_char_p, i64, vp_, vp_, vp_, vp_]
        L.kimg_gacc_text.restype, L.kimg_gacc_text.argtypes = vp_, [vp_]
        L.kimg_free.restype, L.kimg_free.argtypes = None, [vp_]
        L.kimg_diag.restype, L.kimg_diag.argtypes = None, [i64, vp_, vp_, vp_, vp_, vp_, vp_, i64, vp_]
        if hasattr(L, "kimg_pmask"):
            L.kimg_pmask.restype = ctypes.c_int
            L.kimg_pmask.argtypes = [i64, i64, i64, vp_, vp_, vp_, vp_, vp_, vp_, i64, vp_]
        if hasattr(L, "kimg_modimg"):
            L.kimg_modimg.restype = None
            L.kimg_modimg.argtypes = [i64, i64, vp_, vp_, vp_, vp_, vp_, vp_, vp_, vp_, ctypes.c_uint64, vp_]
        L.kimg_face.restype = vp_
        L.kimg_face.argtypes = [vp_, i64, i64, vp_, vp_, vp_, vp_, vp_, vp_, i64, ctypes.c_char_p, vp_, vp_]
        L.kimg_select_rows.restype, L.kimg_select_rows.argtypes = i64, [i64, vp_, vp_, vp_, vp_, vp_, vp_]
        _KIMG[0] = L
    return _KIMG[0]


def log(msg):
    print(f"[{time.time() - T0:8.1f} s] {msg}", flush=True)


def arg(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


# 2026-12-01, --zero-diag T (default 1e-7, kfr2's rule): a row counts as zero at a probe's optimum when
# its scaled diagonal is below T of the block's largest. SU(4) L10 at 2g >= 8: the optimum carries the next level's
# direction at ~sqrt(gap), rows of the pure direction's kernel sit at 1e-6 .. 1e-9 and the face was not found (one row).
# A direction is still accepted only after the exact PSD test; a threshold too large can only lose a direction.
ZERO_DIAG = float(sys.argv[sys.argv.index("--zero-diag") + 1]) if "--zero-diag" in sys.argv else 1e-7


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
I64 = 2 ** 63


def residues(num, den, big):
    """the values num/den (den = 0: big[num]) mod p, as kfr.py's modp of each Fraction"""
    vp = np.zeros(len(num), dtype=np.int64)
    if not len(num):
        return vp
    ok = den > 0
    if ok.any():
        d = den[ok]
        u, inv = np.unique(d, return_inverse=True)
        ui = np.array([pow(int(x) % P, -1, P) for x in u], dtype=np.int64)
        vp[ok] = ((num[ok] % P) * ui[inv]) % P
    for t in np.nonzero(~ok)[0].tolist():
        vp[t] = modp(big[int(num[t])])
    return vp


def floats(num, den, big):
    """the values as floats, correctly rounded (as float(Fraction)): num/den in double when both are exact doubles"""
    vf = np.zeros(len(num), dtype=np.float64)
    if not len(num):
        return vf
    fast = (den > 0) & (np.abs(num) <= 2 ** 53) & (den <= 2 ** 53)
    vf[fast] = num[fast].astype(np.float64) / den[fast].astype(np.float64)
    for t in np.nonzero(~fast)[0].tolist():
        d = int(den[t])
        vf[t] = ffloat(Fraction(int(num[t]), d) if d else big[int(num[t])])
    return vf


def split_values(vals, big):
    """Fractions -> (num, den) int64 arrays; values beyond int64 appended to big (den 0, num = their index)"""
    num = np.zeros(len(vals), dtype=np.int64)
    den = np.zeros(len(vals), dtype=np.int64)
    for i, q in enumerate(vals):
        q = Fraction(q)
        if -I64 < q.numerator < I64 and q.denominator < I64:
            num[i], den[i] = q.numerator, q.denominator
        else:
            num[i] = len(big)
            big.append(q)
    return num, den


def d_handle(d):
    """v14: an exact direction d (dict key -> Fraction) prepared once for Block.exact_at's C route: (libkimg basis
    handle of the one integer vector d * DD, the keys' column map, DD), or None without libkimg"""
    kl = kimg_lib()
    if kl is None or not d:
        return None
    keys = sorted(int(k) for k in d)
    DD = 1
    for q in d.values():
        DD = _lcm(DD, Fraction(q).denominator)
    ints = [Fraction(d[k]).numerator * (DD // Fraction(d[k]).denominator) for k in keys]
    h = kl.kimg_basis((f"{len(keys)} 1\n" + "\n".join(map(hx, ints)) + "\n1\n").encode())
    if not h:
        raise SystemExit("kimg_basis failed (direction)")
    cm = -np.ones(KTOT[0], dtype=np.int64)
    cm[np.array(keys, dtype=np.int64)] = np.arange(len(keys))
    return (h, cm, DD)


def d_free(dh):
    if dh is not None:
        kimg_lib().kimg_basis_free(dh[0])


def zgcd(a, b):
    """gcd of two fmpz (v16: GMP's; math.gcd is quadratic, and the probes' exact bases reach 1e5 bits at SU(3) L12)"""
    return a.gcd(b)


def zlcm(a, b):
    if a == 0 or b == 0:
        return flint.fmpz(0)
    return (a // a.gcd(b)) * b


def hx(x):
    """an integer as hexadecimal text (linear in its length; str() is quadratic)"""
    return format(int(x), "x")


# ---------------------------------------------------------------------------------------------------------- v18
# A block at an exact direction d without its exact image. At SU(3) L12 the 2g >= 18 direction has integer entries of
# 7e5 bits: the exact image costs a 7e5-bit multiply-add per record (about a billion records, twice), and its kernel
# and PSD test work on entries that size. What the reduction needs from B(d) is its zero pattern, the kernel of its
# nonzero part and that it is PSD: the image modulo 61-bit primes (a word operation per record: kimg_modimg), the
# kernel by its rank profile and rational reconstruction over as many primes as its entries need, checked against a
# fresh prime, and positive definiteness of the pivot block certified in ball arithmetic (libkflint kflint_pd).
_PRIMES61 = []
LASTDIR = []  # [d, DirCtx] of the direction run_probe accepted on this route, for the main loop


def _is_prime64(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d_, r_ = n - 1, 0
    while d_ % 2 == 0:
        d_ //= 2
        r_ += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d_, n)
        if x in (1, n - 1):
            continue
        for _ in range(r_ - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def prime61(i):
    """the i-th prime below 2^61 (downwards from 2^61 - 1)"""
    while len(_PRIMES61) <= i:
        n = (_PRIMES61[-1] - 2) if _PRIMES61 else 2 ** 61 - 1
        while not _is_prime64(n):
            n -= 2
        _PRIMES61.append(n)
    return _PRIMES61[i]


def ratrec(a, m):
    """the rational n/d with n = a d (mod m), |n| and d at most sqrt(m / 2), or None"""
    from math import gcd, isqrt
    bound = isqrt(m // 2)
    r0, r1, s0, s1 = m, a % m, 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound:
        return None
    if s1 < 0:
        r1, s1 = -r1, -s1
    if gcd(r1, s1) != 1:
        return None
    return (r1, s1)


_KHP = [None, False]
UNDECIDED = {}  # v19: grade -> why its probe decided nothing reliable (printed with the final line)


def khp_lib():
    """libkhp.so (elim/khp.c) through ctypes, or None (--khp PATH not given): the probes on supports beyond
    --exact-support (v19): rank profile, the basis to K bits, one exact vector by Dixon lifting"""
    if _KHP[1]:
        return _KHP[0]
    _KHP[1] = True
    path = arg("--khp", None)
    if path:
        import ctypes
        L = ctypes.CDLL(path)
        vp_, i64 = ctypes.c_void_p, ctypes.c_int64
        L.khp_new.restype, L.khp_new.argtypes = vp_, [i64, i64, i64]
        L.khp_row.restype, L.khp_row.argtypes = ctypes.c_int, [vp_, i64, i64, vp_, vp_]
        L.khp_row_hex.restype, L.khp_row_hex.argtypes = ctypes.c_int, [vp_, i64, ctypes.c_char_p]
        L.khp_profile.restype, L.khp_profile.argtypes = i64, [vp_]
        L.khp_get.restype, L.khp_get.argtypes = None, [vp_, vp_, vp_, vp_]
        L.khp_drop_rows.restype, L.khp_drop_rows.argtypes = None, [vp_]
        L.khp_basis.restype, L.khp_basis.argtypes = ctypes.c_int, [vp_, i64, i64, i64, vp_]
        L.khp_basis_col.restype, L.khp_basis_col.argtypes = vp_, [vp_, i64]
        L.khp_text_free.restype, L.khp_text_free.argtypes = None, [vp_]
        L.khp_solve.restype, L.khp_solve.argtypes = ctypes.c_int, [vp_, ctypes.c_char_p, vp_]
        L.khp_sol_hex.restype, L.khp_sol_hex.argtypes = ctypes.c_char_p, [vp_, i64]
        L.khp_free.restype, L.khp_free.argtypes = None, [vp_]
        if hasattr(L, "khp_drop_lu"):
            L.khp_drop_lu.restype, L.khp_drop_lu.argtypes = None, [vp_]
        if hasattr(L, "khp_time"):
            L.khp_time.restype, L.khp_time.argtypes = ctypes.c_double, [vp_, i64]
        _KHP[0] = L
    return _KHP[0]


class DirCtx:
    """an integer direction (dict key -> Fraction with denominator 1) prepared for the modular route"""

    def __init__(self, d):
        import threading
        self.keys = sorted(int(k) for k in d)
        self.ints = [int(Fraction(d[k]).numerator) for k in self.keys]
        self.dflag = np.zeros(KTOT[0], dtype=np.uint8)
        self.dflag[np.array(self.keys, dtype=np.int64)] = 1
        self.colmap = -np.ones(KTOT[0], dtype=np.int64)
        self.colmap[np.array(self.keys, dtype=np.int64)] = np.arange(len(self.keys))
        self._dres, self._balls, self._text = {}, {}, None
        self._lock = threading.Lock()
        self.cache = {}

    def dres(self, p):
        with self._lock:
            a = self._dres.get(p)
            if a is None:
                a = np.zeros(KTOT[0], dtype=np.uint64)
                a[np.array(self.keys, dtype=np.int64)] = np.array([x % p for x in self.ints], dtype=np.uint64)
                self._dres[p] = a
            return a

    def ball(self, prec):
        with self._lock:
            h = self._balls.get(prec)
            if h is None:
                if self._text is None:
                    self._text = (f"{len(self.keys)}\n" + "\n".join(map(hx, self.ints)) + "\n").encode()
                h = kflint_lib().kflint_dball_new(self._text, prec)
                if not h:
                    raise SystemExit("kflint_dball_new failed")
                self._balls[prec] = h
            return h

    def free(self):
        for h in self._balls.values():
            kflint_lib().kflint_dball_free(h)
        self._balls, self._dres, self._text, self.cache = {}, {}, None, {}


def block_modimg(B, dctx, p):
    """the block at the direction modulo the prime p: n x n uint64"""
    import ctypes
    M = np.zeros((B.n, B.n), dtype=np.uint64)
    bigres = np.array([(q.numerator % p) * pow(q.denominator % p, -1, p) % p for q in B.big] or [0], dtype=np.uint64)
    dres = dctx.dres(p)
    kimg_lib().kimg_modimg(B.n, len(B.lo), B.lo.ctypes.data, B.hi.ctypes.data, B.key.ctypes.data, B.num.ctypes.data,
                           B.den.ctypes.data, bigres.ctypes.data, dctx.dflag.ctypes.data, dres.ctypes.data,
                           ctypes.c_uint64(p), M.ctypes.data)
    return M


def _rref_mod(Ms, p):
    """reduced echelon form of a square uint64 matrix modulo p: (rows as lists of ints, pivot columns)"""
    n = Ms.shape[0]
    R, rk = flint.nmod_mat(n, n, [int(x) for x in Ms.ravel()], p).rref()
    rows = [[int(R[i, j]) for j in range(n)] for i in range(rk)]
    piv = [next(j for j in range(n) if rows[i][j]) for i in range(rk)]
    return rows, piv


def block_shape(B, dctx):
    """the image's zero pattern and rank profile from two primes: {"zero"} or {"S": rows with a nonzero diagonal,
    "bad": a row with a zero diagonal and a nonzero entry (not PSD), "I": pivot columns of the S x S part (indices into
    S), "R": its reduced echelon form modulo prime 0}"""
    p0, p1 = prime61(0), prime61(1)
    M0, M1 = block_modimg(B, dctx, p0), block_modimg(B, dctx, p1)
    nz = (M0 != 0) | (M1 != 0)
    if not nz.any():
        return {"zero": True}
    dg = np.diag(nz).copy()
    S = np.nonzero(dg)[0].tolist()
    info = {"zero": False, "S": S, "bad": bool(nz[~dg].any())}
    if info["bad"] or not S:
        info["bad"] = True
        return info
    ix = np.ix_(S, S)
    R0, piv0 = _rref_mod(M0[ix], p0)
    R1, piv1 = _rref_mod(M1[ix], p1)
    if piv0 != piv1:  # one of the two primes is unlucky for this block: a third decides
        R2, piv2 = _rref_mod(block_modimg(B, dctx, prime61(2))[ix], prime61(2))
        if piv2 == piv1:
            piv0 = piv1
        elif piv2 != piv0:
            piv0 = max((piv0, piv1, piv2), key=len)
    info["I"] = piv0
    return info


def block_verdict(B, dctx):
    """block_shape plus "psd": 1 PSD, 0 not, None undecided (the caller's exact route); cached in dctx.cache"""
    info = block_shape(B, dctx)
    if not info["zero"]:
        if info["bad"]:
            info["psd"] = 0
        else:
            S, I = info["S"], info["I"]
            rowpos = -np.ones(B.n, dtype=np.int32)
            rowpos[np.array([S[i] for i in I], dtype=np.int64)] = np.arange(len(I), dtype=np.int32)
            res = 0
            for prec in (256, 2048):
                res = kflint_lib().kflint_pd(dctx.ball(prec), B.n, len(B.lo), B.lo.ctypes.data, B.hi.ctypes.data,
                                             B.key.ctypes.data, B.num.ctypes.data, B.den.ctypes.data, len(B.big),
                                             B.bigtext(), dctx.colmap.ctypes.data, rowpos.ctypes.data, len(I))
                if res != 0:
                    break
            info["psd"] = 1 if res == 1 else 0 if res == -1 else None
    dctx.cache[B.b] = info
    return info


def block_kernel(B, dctx, info, maxp=600):
    """the kernel of the image's S x S part as nullspace_q gives it (a primitive integer vector per free column of the
    reduced echelon form), from the echelon forms modulo primes: CRT, rational reconstruction when it is stable over
    two prime counts, then a check of M v = 0 modulo a fresh prime. None when maxp primes do not settle it."""
    from math import gcd
    S, I = info["S"], info["I"]
    nS = len(S)
    Iset = set(I)
    free = [j for j in range(nS) if j not in Iset]
    if not free:
        return []
    ix = np.ix_(S, S)
    X, acc, prev, used, at, next_try = None, 1, None, 0, 0, 2
    while at < maxp:
        p = prime61(at)
        at += 1
        R, piv = _rref_mod(block_modimg(B, dctx, p)[ix], p)
        if piv != I:
            continue
        Xp = [[R[i][j] for j in free] for i in range(len(I))]
        if X is None:
            X, acc = Xp, p
        else:
            inv = pow(acc, -1, p)
            X = [[x + acc * (((xp - x) % p) * inv % p) for x, xp in zip(rx, rxp)] for rx, rxp in zip(X, Xp)]
            acc *= p
        used += 1
        if used < next_try:
            continue
        next_try = used + max(1, used // 3)
        cand = [[ratrec(x, acc) for x in rx] for rx in X]
        if any(c is None for rc in cand for c in rc):
            prev = None
            continue
        if cand != prev:
            prev = cand
            next_try = used + 1
            continue
        q = prime61(at)  # a prime outside the product: every row of the image on every vector
        at += 1
        Mq = block_modimg(B, dctx, q)[ix]
        good = True
        for jf, j in enumerate(free):
            vq = [0] * nS
            vq[j] = 1
            for i, pc in enumerate(I):
                n_, d_ = cand[i][jf]
                vq[pc] = (-n_ % q) * pow(d_ % q, -1, q) % q
            if any(sum(int(Mq[r_, c_]) * vq[c_] for c_ in range(nS)) % q for r_ in range(nS)):
                good = False
                break
        if not good:
            prev = None
            continue
        vecs = []
        for jf, j in enumerate(free):
            den = 1
            for i in range(len(I)):
                den = _lcm(den, cand[i][jf][1])
            iv = [0] * nS
            iv[j] = den
            g = den
            for i, pc in enumerate(I):
                n_, d_ = cand[i][jf]
                x = -n_ * (den // d_)
                if x:
                    iv[pc] = x
                    g = gcd(g, abs(x))
            vecs.append([x // g for x in iv])
        return vecs
    return None


def rows_records(B, rows, flag):
    """for the rows given (a list), the block's records with flag[key] in each, as index lists in row_records' order (the
    records with lo = row ascending, then those with hi = row); by a C scan of the block, without its row index"""
    kl = kimg_lib()
    rowflag = np.zeros(B.n, dtype=np.uint8)
    rowflag[np.array(rows, dtype=np.int64)] = 1
    args = (len(B.lo), B.lo.ctypes.data, B.hi.ctypes.data, B.key.ctypes.data, flag.ctypes.data, rowflag.ctypes.data)
    cnt = kl.kimg_select_rows(*args, None)
    first, second = {}, {}
    if cnt:
        sel = np.zeros(cnt, dtype=np.int64)
        kl.kimg_select_rows(*args, sel.ctypes.data)
        rs = set(rows)
        for t, a, c in zip(sel.tolist(), B.lo[sel].tolist(), B.hi[sel].tolist()):
            if a in rs:
                first.setdefault(a, []).append(t)
            if c != a and c in rs:
                second.setdefault(c, []).append(t)
    return {i: np.array(first.get(i, []) + second.get(i, []), dtype=np.int64) for i in rows}


class Block:
    """a block in its current coordinates: records (lo <= hi, key, exact value) as numpy arrays, the values as reduced
    int64 fractions num/den (den 0: the Fraction big[num]), plus residues mod p and floats"""

    def __init__(self, b, n, label, lo, hi, key, num, den, big=None):
        self.b, self.n, self.label = b, n, label
        self.big = list(big) if big else []
        self.set(lo, hi, key, num, den)

    def set(self, lo, hi, key, num, den, vp=None):
        ca = np.ascontiguousarray
        self.lo, self.hi, self.key = ca(lo, dtype=np.int32), ca(hi, dtype=np.int32), ca(key, dtype=np.int32)
        self.num, self.den = ca(num, dtype=np.int64), ca(den, dtype=np.int64)
        # residues < 2^31 (every product is taken with an int64 array); vp given: the kept records' (v5), not made again
        self.vp = ca(vp, dtype=np.int32) if vp is not None else residues(self.num, self.den, self.big).astype(np.int32)
        self._vf = None
        self._rows = None
        self._diag = None

    def bigtext(self):
        """the block's big values for libkimg, "num den" a line in hexadecimal (cached while the list keeps its length)"""
        c = getattr(self, "_bt", None)
        if c is None or c[0] != len(self.big):
            c = (len(self.big), "".join(f"{q.numerator:x} {q.denominator:x}\n" for q in self.big).encode())
            self._bt = c
        return c[1]

    def diag(self):
        """the indices of the diagonal records (cached)"""
        if self._diag is None:
            self._diag = np.nonzero(self.lo == self.hi)[0]
        return self._diag

    @property
    def vf(self):
        """the values as floats, made when the numerical branch first asks (v3: 8 bytes a record not held otherwise)"""
        if self._vf is None:
            self._vf = floats(self.num, self.den, self.big)
        return self._vf

    def exact(self, idx):
        """the exact values of the records idx, as Fractions"""
        out = []
        for t in np.asarray(idx, dtype=np.int64).tolist():
            d = int(self.den[t])
            out.append(Fraction(int(self.num[t]), d) if d else self.big[int(self.num[t])])
        return out

    def state(self):
        return (self.b, self.n, self.label, self.lo, self.hi, self.key, self.num, self.den, self.big)

    def row_records(self, i):
        """indices of the records in row (or column) i"""
        if self._rows is None:
            it = np.int32 if len(self.lo) < 2 ** 31 - 1 else np.int64
            idx = np.concatenate([np.arange(len(self.lo), dtype=it), np.arange(len(self.lo), dtype=it)[self.lo != self.hi]])
            rr = np.concatenate([self.lo, self.hi[self.lo != self.hi]])
            o = np.argsort(rr, kind="stable")
            st = np.searchsorted(rr[o], np.arange(self.n + 1))
            self._rows = (idx[o], st)
        idx, st = self._rows
        return idx[st[i]:st[i + 1]]

    def at(self, y):
        """the block at key values y (mod p), n x n"""
        M = np.zeros((self.n, self.n), dtype=np.int64)
        kl = kimg_lib()
        if kl is not None and len(self.lo):
            yc = np.ascontiguousarray(y, dtype=np.int64)
            kl.kimg_at(len(self.lo), self.lo.ctypes.data, self.hi.ctypes.data, self.key.ctypes.data, self.vp.ctypes.data,
                       self.n, yc.ctypes.data, P, M.ctypes.data)
            return M % P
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
        self.set(np.minimum(lo, hi), np.maximum(lo, hi), self.key[m], self.num[m], self.den[m], vp=self.vp[m])

    def exact_at(self, d, dh=None):
        """the block at exact key values d (dict key -> Fraction), as a list of lists of Fractions. kfr2 v2: the sums in
        integers over one common denominator (records' DB times the direction's DD), one Fraction per nonzero entry
        (kfr.py added a Fraction per record: 309 s of gcd at SU(3) L10); the same exact values. dh (v14, d_handle(d)):
        the sums in C (libkimg kimg_face over every row: GMP, no Python object per record; SU(3) L12's first
        direction spent ~10 min here in numpy object arrays)"""
        n = self.n
        M = [[Fraction(0)] * n for _ in range(n)]
        if not d:
            return M
        if dh is not None:
            import ctypes
            kl = kimg_lib()
            ones = np.ones(n, dtype=np.uint8)
            bt = self.bigtext()
            ptr = kl.kimg_face(dh[0], n, len(self.lo), self.lo.ctypes.data, self.hi.ctypes.data, self.key.ctypes.data,
                               self.num.ctypes.data, self.den.ctypes.data, dh[1].ctypes.data, len(self.big), bt,
                               ones.ctypes.data, ones.ctypes.data)
            if not ptr:
                raise SystemExit(f"kimg_face failed (exact_at) on block {self.b}")
            lines = ctypes.string_at(ptr).decode().split("\n")
            kl.kimg_free(ptr)
            D = int(lines[0], 16) * dh[2]
            for ln in lines[1:]:
                if ln:
                    a_, c_, x_ = ln.split(" ")
                    a_, c_ = int(a_), int(c_)
                    q = Fraction(int(x_, 16), D)
                    M[a_][c_] = q
                    if a_ != c_:
                        M[c_][a_] = q
            return M
        sel = np.nonzero(np.isin(self.key, np.fromiter(d.keys(), dtype=np.int64)))[0]
        if not len(sel):
            return M
        den, num = self.den[sel], self.num[sel]
        DB = 1
        for q in np.unique(den[den > 0]).tolist():
            DB = _lcm(DB, int(q))
        bigs = np.nonzero(den == 0)[0].tolist()
        for j in bigs:
            DB = _lcm(DB, self.big[int(num[j])].denominator)
        DD = 1
        for q in d.values():
            DD = _lcm(DD, Fraction(q).denominator)
        u_, inv_ = np.unique(den, return_inverse=True)
        fac = np.array([DB // int(x) if x > 0 else 0 for x in u_.tolist()], dtype=object)
        w = num.astype(object) * fac[inv_]
        for j in bigs:
            w[j] = int(self.big[int(num[j])] * DB)
        dint = {int(k): (Fraction(q).numerator * (DD // Fraction(q).denominator)) for k, q in d.items()}
        x = np.array([dint[k] for k in self.key[sel].tolist()], dtype=object)
        prod = w * x
        lo, hi = self.lo[sel].astype(np.int64), self.hi[sel].astype(np.int64)
        Mi = np.zeros((n, n), dtype=object)
        np.add.at(Mi, (lo, hi), prod)
        off = lo != hi
        np.add.at(Mi, (hi[off], lo[off]), prod[off])
        D = DB * DD
        for a, c in zip(*np.nonzero(Mi)):
            M[int(a)][int(c)] = Fraction(int(Mi[a, c]), D)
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
        kl = kimg_lib()
        if kl is not None:
            # v3: the records with a row in S rewritten in C (libkimg kimg_project: the same sums, exact, and the new
            # records in the dict's first-insertion order); kfr.py's loop was a Fraction operation per record and vector.
            # v15: kernel vectors with entries beyond 31 bits (SU(3) L12, 2g >= 18) through kimg_projectz (GMP
            # vectors, passed as text), not the Python loop
            spos = -np.ones(self.n, dtype=np.int32)
            spos[np.array(S, dtype=np.int64)] = np.arange(len(S), dtype=np.int32)
            ni32 = np.ascontiguousarray(newidx, dtype=np.int32)
            bt = self.bigtext()
            small = all(abs(int(x)) < 2 ** 31 for vec_ in vecs for x in vec_) and "--project-big" not in sys.argv
            if small:
                Vv = np.ascontiguousarray(np.array(vecs, dtype=np.int64).reshape(k, len(S)))
                h = kl.kimg_project(len(self.lo), self.lo.ctypes.data, self.hi.ctypes.data, self.key.ctypes.data,
                                    self.num.ctypes.data, self.den.ctypes.data, len(self.big), bt, spos.ctypes.data,
                                    ni32.ctypes.data, base, k, len(S), Vv.ctypes.data)
            else:
                vt = ("\n".join(hx(x) for vec_ in vecs for x in vec_) + "\n").encode()
                h = kl.kimg_projectz(len(self.lo), self.lo.ctypes.data, self.hi.ctypes.data, self.key.ctypes.data,
                                     self.num.ctypes.data, self.den.ctypes.data, len(self.big), bt, spos.ctypes.data,
                                     ni32.ctypes.data, base, k, len(S), vt)
            if not h:
                raise SystemExit(f"kimg_project failed on block {self.b}")
            nn = kl.kimg_project_n(h)
            plo, phi, pkey = np.zeros(nn, np.int32), np.zeros(nn, np.int32), np.zeros(nn, np.int32)
            pnum, pden = np.zeros(nn, np.int64), np.zeros(nn, np.int64)
            kl.kimg_project_get(h, plo.ctypes.data, phi.ctypes.data, pkey.ctypes.data, pnum.ctypes.data, pden.ctypes.data)
            nb_ = kl.kimg_project_nbig(h)
            if nb_:
                off_ = len(self.big)
                for ln in kl.kimg_project_big(h).decode().split("\n"):
                    if ln:
                        a_, d_ = ln.split(" ")
                        self.big.append(Fraction._from_coprime_ints(int(a_, 16), int(d_, 16)))
                pnum[pden == 0] += off_
            kl.kimg_project_free(h)
            self.n = base + k
            vpn = np.concatenate([self.vp[keep], residues(pnum, pden, self.big).astype(np.int32)])
            self.set(np.concatenate([lo, plo.astype(np.int64)]), np.concatenate([hi, phi.astype(np.int64)]),
                     np.concatenate([self.key[keep].astype(np.int64), pkey.astype(np.int64)]),
                     np.concatenate([self.num[keep], pnum]), np.concatenate([self.den[keep], pden]), vp=vpn)
            return
        touched = np.nonzero(~keep)[0]
        for t, val in zip(touched.tolist(), self.exact(touched)):
            a, c, key = int(self.lo[t]), int(self.hi[t]), int(self.key[t])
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
        new = [(x, y, key, val) for (x, y, key), val in acc.items() if val]
        nnum, nden = split_values([q for (_x, _y, _k, q) in new], self.big)
        self.n = base + k
        self.set(np.concatenate([lo, np.array([min(x, y) for (x, y, _k, _q) in new], dtype=np.int64)]),
                 np.concatenate([hi, np.array([max(x, y) for (x, y, _k, _q) in new], dtype=np.int64)]),
                 np.concatenate([self.key[keep].astype(np.int64), np.array([kk for (_x, _y, kk, _q) in new], dtype=np.int64)]),
                 np.concatenate([self.num[keep], nnum]), np.concatenate([self.den[keep], nden]))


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


def _qdiv(x, D):
    """int x / int D as a correctly rounded float (0 for 0), as ffloat(Fraction(x, D))"""
    if not x:
        return 0.0
    try:
        return int(x) / D
    except OverflowError:
        return ffloat(Fraction(int(x), D))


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


def nullspace_sparse(srows, ncols, note=None, want_piv=False):
    """nullspace_q of the integer matrix with sparse rows srows (dicts column -> int): the same primitive vectors, without
    the rational echelon form of the whole matrix (SU(3) L10, 2,800 x 1,968: ~250 s). Modulo p: the pivot columns (the
    echelon form of the row space, a tall matrix sketched by ncols + 16 random combinations of its rows) and a basis of
    rows; then the square system A[rows, pivots] X = -A[rows, free] exactly (FLINT: Dixon lifting or multimodular), a
    vector per free column as nullspace_q makes it; every row checked on every vector modulo a second prime. None when
    a step fails (the caller falls back to nullspace_q)."""
    from math import gcd
    tk = time.time()
    nr = len(srows)
    ri, ci, cv, cv2 = [], [], [], []
    for i, r in enumerate(srows):
        for c, x in r.items():
            ri.append(i), ci.append(c), cv.append(x % P), cv2.append(x % P2)
    ri, ci = np.array(ri, dtype=np.int64), np.array(ci, dtype=np.int64)
    A = np.zeros((nr, ncols), dtype=np.int64)
    A[ri, ci] = cv
    As = A
    if nr > ncols + 16:
        As = matmul_mod(NPRNG2.integers(0, P, size=(ncols + 16, nr), dtype=np.int64), A)
    Rm, rk = nm(As).rref()
    if rk == ncols:
        return ([], list(range(ncols))) if want_piv else []  # full column rank modulo p, so over Q: no null vector
    if rk == 0:
        return None
    piv = (to_np(Rm)[:rk] != 0).argmax(axis=1).tolist()
    pset = set(piv)
    free = [j for j in range(ncols) if j not in pset]
    Rt, rk2 = nm(A[:, piv].T.copy()).rref()  # rk x nr: its pivot columns are a basis of rows
    if rk2 != rk:
        return None
    rsel = (to_np(Rt)[:rk] != 0).argmax(axis=1).tolist()
    del Rm, Rt, A, As
    cpos = {c: i for i, c in enumerate(piv)}
    fpos = {c: j for j, c in enumerate(free)}
    nf = len(free)
    kf = kflint_lib()
    if kf is not None:
        # v5: FLINT's Dixon lifting with every right-hand side at once (libkflint), the system passed as text
        import ctypes
        Arow = [[0] * rk for _ in range(rk)]
        Brow = [[0] * nf for _ in range(rk)]
        for i, r in enumerate(rsel):
            for c, x in srows[r].items():
                if c in cpos:
                    Arow[i][cpos[c]] = x
                else:
                    Brow[i][fpos[c]] = -x
        txt = (f"{rk} {nf}\n" + "\n".join("\n".join(map(hx, row)) for row in Arow) + "\n"
               + "\n".join("\n".join(map(hx, row)) for row in Brow) + "\n")
        del Arow, Brow
        tk = tick("nullspace: mod-p rank profile and the square system", tk)
        hsol = kf.kflint_solve(txt.encode(), max(1, int(arg("--threads", "8"))))
        del txt
        if not hsol:
            if note:
                note("  nullspace_sparse: the Dixon solve failed; the rational echelon form instead")
            return None
        toks = ctypes.string_at(hsol).decode().split("\n")
        kf.kflint_free(hsol)
        tk = tick("nullspace: exact solve (FLINT)", tk)

        def colq(jf):
            out_ = []
            for i in range(rk):
                a_, d_ = toks[i * nf + jf].split(" ")
                out_.append((flint.fmpz(int(a_, 16)), flint.fmpz(int(d_, 16))))
            return out_
    else:
        Asq, Bm = flint.fmpz_mat(rk, rk), flint.fmpz_mat(rk, nf)
        for i, r in enumerate(rsel):
            for c, x in srows[r].items():
                if c in cpos:
                    Asq[i, cpos[c]] = x
                else:
                    Bm[i, fpos[c]] = -x
        tk = tick("nullspace: mod-p rank profile and the square system", tk)
        try:
            X = Asq.solve(Bm)
        except Exception as e:  # a singular system (an unlucky prime) or another python-flint: the caller's exact route
            if note:
                note(f"  nullspace_sparse: solve failed ({type(e).__name__}); the rational echelon form instead")
            return None
        if not isinstance(X, flint.fmpq_mat):
            return None
        tk = tick("nullspace: exact solve (FLINT)", tk)

        def colq(jf):
            return [(X[i, jf].p, X[i, jf].q) for i in range(rk)]
    vecs = []
    for jf, j in enumerate(free):
        cq = colq(jf)  # v16: FLINT integers throughout (GMP gcds), Python ints at the end
        den = flint.fmpz(1)
        for (_a, d_) in cq:
            den = zlcm(den, d_)
        g = den
        xs = []
        for i, (a_, d_) in enumerate(cq):
            x = a_ * (den // d_)
            if x != 0:
                xs.append((piv[i], x))
                g = zgcd(g, x)
        iv = [0] * ncols
        iv[j] = int(den // g)
        for pc, x in xs:
            iv[pc] = int(x // g)
        vecs.append(iv)
    V2 = np.array([[x % P2 for x in vec_] for vec_ in vecs], dtype=np.int64).T.copy()  # ncols x v
    cv2 = np.array(cv2, dtype=np.int64)
    res = np.zeros((nr, len(vecs)), dtype=np.int64)
    for c0 in range(0, len(ri), 200000):
        sl = slice(c0, c0 + 200000)
        np.add.at(res, ri[sl], (cv2[sl][:, None] * V2[ci[sl]]) % P2)
        res %= P2
    if res.any():
        if note:
            note("  nullspace_sparse: the vectors fail a row modulo the second prime; the rational echelon form instead")
        return None
    tick("nullspace: vectors and the check", tk)
    return (vecs, piv) if want_piv else vecs


def arb_pd(A, prec):
    """a symmetric matrix of exact rationals (list of lists of fmpq): True when positive definite, False when not
    positive semidefinite, None when undecided at this precision; all three certified in ball arithmetic (FLINT arb):
    Schur complements by halves, A positive definite iff A11 is and A22 - A21 A11^-1 A12 is; a diagonal entry
    certainly <= 0 of a Schur complement refutes it"""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        def rec(Am, n):
            for i in range(n):
                dgi = Am[i][i]
                if dgi < 0:
                    return False
                if not (dgi > 0):
                    return None
            if n == 1:
                return True
            k = n // 2
            r1 = rec([row[:k] for row in Am[:k]], k)
            if r1 is not True:
                return r1
            A11 = flint.arb_mat(k, k, [x for row in Am[:k] for x in row[:k]])
            A12 = flint.arb_mat(k, n - k, [x for row in Am[:k] for x in row[k:]])
            try:
                X = A11.solve(A12)
            except ZeroDivisionError:
                return None
            Sx = flint.arb_mat(n - k, n - k, [x for row in Am[k:] for x in row[k:]]) - A12.transpose() * X
            return rec([[Sx[i, j] for j in range(n - k)] for i in range(n - k)], n - k)

        n = len(A)
        return rec([[flint.arb(x) for x in row] for row in A], n)
    finally:
        flint.ctx.prec = old


FALLBACKS = {}


def fallback_note(what):
    """a slow route taken where a fast one exists: counted, and printed once per kind (v17)"""
    FALLBACKS[what] = FALLBACKS.get(what, 0) + 1
    if FALLBACKS[what] == 1:
        log(f"  NOTE slow route taken: {what} (counted from now on)")


def exact_psd_big(Ai, nS):
    """the integer symmetric matrix Ai (list of lists, nS x nS, every diagonal entry positive): +1 PSD, 0 not, None
    when this route cannot decide (the caller eliminates exactly). v17, for entries of thousands of bits, where the
    fraction-free elimination's entries grow to nS times that: the rank and the kernel modulo p and by one exact solve
    (nullspace_sparse: the pivot columns I, the kernel vectors checked on every row), then the pivot block Ai[I][I]
    certified positive definite in ball arithmetic. A symmetric matrix of rank |I| with Ai[I][I] positive definite is
    congruent to Ai[I][I] + 0, hence PSD; and if Ai[I][I] is not PSD, neither is Ai."""
    srows = [{j: x for j, x in enumerate(row) if x} for row in Ai]
    res = nullspace_sparse(srows, nS, None, want_piv=True)
    if res is None:
        return None
    _vecs, piv = res
    sub = [[flint.fmpq(Ai[i][j]) for j in piv] for i in piv]
    mb = max((abs(x).bit_length() for row in Ai for x in row), default=1)
    for prec in (256, 2048, 2 * mb + 256):  # relative precision of the balls (the last: beyond the entries' own length)
        r_ = arb_pd(sub, prec)
        if r_ is True:
            return 1
        if r_ is False:
            return 0
    return None


def exact_psd(M):
    """+1 PSD (exact elimination), 0 not PSD; M a list of lists of Fractions (symmetric). kfr2 v3: the rows with a zero
    diagonal must vanish (checked), the others are eliminated in integers, fraction-free with diagonal pivots (the
    remaining matrix is a positive multiple of the Schur complement): the same answer as kfr.py's elimination over all
    rows in Fractions (rank x rows x n Fraction operations a block)"""
    n = len(M)
    S = []
    for i in range(n):
        d = M[i][i]
        if d < 0:
            return 0
        if d > 0:
            S.append(i)
    Sset = set(S)
    for i in range(n):
        row = M[i]
        if i in Sset:
            for j in range(n):
                if j not in Sset and row[j] != 0:
                    return 0
        else:
            for j in range(n):
                if row[j] != 0:
                    return 0
    if not S:
        return 1
    den = 1
    for i in S:
        for j in S:
            q = M[i][j]
            if q:
                den = _lcm(den, q.denominator)
    A = [[int(M[i][j] * den) for j in S] for i in S]
    mbits = max((abs(x).bit_length() for row in A for x in row), default=1)
    if ("--psd-arb" in sys.argv and len(S) >= 2) or (len(S) >= 6 and mbits * len(S) >= 20000):
        r_ = exact_psd_big(A, len(S))
        if r_ is not None:
            return r_
        fallback_note(f"exact_psd: fraction-free elimination of a {len(S)} x {len(S)} block with {mbits}-bit entries")
    alive = list(range(len(S)))
    prev = 1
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
        rowp = A[piv]
        rest = [i for i in alive if i != piv]
        for i in rest:
            f = A[i][piv]
            Ai_ = A[i]
            for j in rest:
                Ai_[j] = (p * Ai_[j] - f * rowp[j]) // prev
        prev = p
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
    try:  # v4: FLINT's own threads (its matrix products and modular solves), as many as --threads
        flint.ctx.threads = max(1, int(arg("--threads", "8")))
    except Exception:
        pass

    def note(msg):
        if "--timing" in sys.argv and not msg.startswith("  "):
            msg += " [rss %.2f GB, peak %.2f GB]" % rss_gb()
        log(msg)
        rep.write(f"[{time.time() - T0:8.1f} s] {msg}\n")
        rep.flush()

    sdp = {f[0]: f[2] for f in table(payload, "sdp") if len(f) >= 3}
    K, unit = int(sdp["variables"]), int(sdp["unit_key"])
    KTOT[0] = K
    binfo = table(payload, "blocks")
    nb = len(binfo)
    lane = [0 if f[4] == "1" else int(f[5]) for f in binfo]
    n0 = [int(f[5]) if f[4] == "1" else 2 * int(f[5]) for f in binfo]
    names = [f"{f[2]} {f[3]}" for f in binfo]
    note(f"{payload}: {K} keys, unit {unit}, {nb} blocks")

    # ---- key growth 2g from the rows payload's coordinates (sector label, reduced count, ...), in key order
    growth = np.zeros(K, dtype=np.int64)
    weight2 = np.zeros(K, dtype=np.int64)  # SU(4) runs: twice the key's weight #X + 2 #Pi + 3/2 #psi (its level)
    at = 0
    for f in table(rows_payload, "coordinates"):
        lab, cnt = f[0], int(f[1])
        g = 0
        w2_ = 0
        for tok in lab.split(","):
            if ":" in tok:
                nme, c = tok.split(":")
                g += 2 * int(c) if nme == "X" else int(c) if nme == "Pi" else 0
                w2_ += 2 * int(c) if nme == "X" else 4 * int(c) if nme == "Pi" else 3 * int(c) if nme == "psi" else 0
        growth[at:at + cnt] = g
        weight2[at:at + cnt] = w2_
        at += cnt
    if at != K:
        raise SystemExit(f"coordinates cover {at} keys, the payload has {K}")
    note(f"key growth 2g: {dict(zip(*np.unique(growth, return_counts=True)))}")
    # 2026-12-01, --max-weight W: the graded probes only over the keys of weight <= W (the others get
    # growth -1, outside every probe of --grades >= 0). SU(4) L10: the subspace at 2g >= 8 is 216-dim on 5,997 keys and
    # its direction does not round, while L9 (the keys of weight <= 8) has it in 3 dimensions on 4 keys.
    if arg("--max-weight", None):
        mw2 = int(round(2 * float(arg("--max-weight", None))))
        note(f"key weight x2: {dict(zip(*np.unique(weight2, return_counts=True)))}")
        growth[weight2 > mw2] = -1
        note(f"--max-weight {arg('--max-weight', None)}: {int((weight2 > mw2).sum())} keys outside the probes; growth now "
             f"{dict(zip(*np.unique(growth, return_counts=True)))}")

    resume = None
    if "--resume" in sys.argv and os.path.exists(os.path.join(out, "kfr_state.pkl")):
        resume = pickle.load(open(os.path.join(out, "kfr_state.pkl"), "rb"))
        note(f"resume from {out}/kfr_state.pkl ({resume.get('tag')}): {len(resume['blocks'])} blocks, {len(resume['cuts'])} cuts, {resume['stats']}")
    # ---- records, made real (as solve_step.cpp): phase classes / two lanes. kfr2: from kentries' arrays, block by
    # block; the records with an int64 value vectorized, the side records (complex or big values) as in kfr.py; the
    # emitted records in kfr.py's order (record position, then lane slot)
    blocks = []
    affine_only = "--affine-only" in sys.argv  # kfr2 v2: only the mod-p affine space (its nullmodp result cached), then stop
    if resume is None and not affine_only:
        ent = arg("--entries", None) or os.path.join(out, "ent")
        if not os.path.exists(ent + ".info"):
            t = time.time()
            r_ = subprocess.run([arg("--kentries", "kentries"), payload, ent], capture_output=True, text=True)
            note("  kentries: " + r_.stderr.strip().replace("\n", "; ") + f" ({time.time() - t:.1f} s)")
            if r_.returncode:
                raise SystemExit("kentries failed")
        info = dict(l.split("\t") for l in open(ent + ".info").read().split("\n") if l)
        nrec = int(info["records"])
        mm = {x: np.memmap(f"{ent}.{x}", dtype=dt, mode="r", shape=(nrec,)) for x, dt in
              (("b", np.int16), ("r", np.int16), ("c", np.int16), ("k", np.int32), ("num", np.int64), ("den", np.int64))}
        side = {}
        with open(ent + ".side") as fs:
            for l in fs:
                i_, v_ = l.rstrip("\n").split("\t")
                side[int(i_)] = qi(v_)
        side_pos = np.array(sorted(side), dtype=np.int64)
        bounds = np.searchsorted(mm["b"], np.arange(nb + 1), side="left")
        if bounds[-1] != nrec:
            raise SystemExit(f"entries: block indices beyond {nb - 1}")
        note(f"entries: {nrec} records, {len(side)} side records ({info.get('side')}), from {ent}")
    def make_block(b):
        s0, s1 = int(bounds[b]), int(bounds[b + 1])
        n = n0[b]
        r = mm["r"][s0:s1].astype(np.int64)
        c = mm["c"][s0:s1].astype(np.int64)
        k = mm["k"][s0:s1].astype(np.int64)
        num = np.array(mm["num"][s0:s1])
        den = np.array(mm["den"][s0:s1])
        sp = side_pos[np.searchsorted(side_pos, s0):np.searchsorted(side_pos, s1)] - s0  # side records in the block
        normal = den > 0
        lo, hi = np.minimum(r, c), np.maximum(r, c)
        big = []
        s_lo, s_hi, s_key, s_val, s_ord = [], [], [], [], []
        if lane[b]:
            nl = lane[b]
            keep = normal & (num != 0)
            pos = np.nonzero(keep)[0]
            e_lo = np.concatenate([lo[pos], lo[pos] + nl])
            e_hi = np.concatenate([hi[pos], hi[pos] + nl])
            e_key = np.concatenate([k[pos], k[pos]])
            e_num = np.concatenate([num[pos], num[pos]])
            e_den = np.concatenate([den[pos], den[pos]])
            e_ord = np.concatenate([4 * pos, 4 * pos + 1])
            for i in sp.tolist():
                rr, cc_, kk = int(r[i]), int(c[i]), int(k[i])
                re_, im_ = side[s0 + i]
                lo1, hi1 = min(rr, cc_), max(rr, cc_)
                blohi = im_ if rr == lo1 else -im_
                for slot, (a, cc, v) in enumerate(((lo1, hi1, re_), (lo1 + nl, hi1 + nl, re_)) + (((lo1, hi1 + nl, -blohi), (hi1, lo1 + nl, blohi)) if lo1 != hi1 else ())):
                    if v:
                        s_lo.append(min(a, cc)), s_hi.append(max(a, cc)), s_key.append(kk), s_val.append(v), s_ord.append(4 * i + slot)
        else:
            # phase classes: every record's edge (r != c), flag 1 for an imaginary value (side records only)
            for i in sp.tolist():
                re_, im_ = side[s0 + i]
                if re_ and im_:
                    raise SystemExit(f"block {b}: an entry with both parts")
                if r[i] == c[i] and im_:
                    raise SystemExit(f"block {b}: imaginary diagonal")
            off = r != c
            codes = np.unique((lo[off & normal] * n + hi[off & normal]))
            edges = [(int(x) // n, int(x) % n, 0) for x in codes]
            for i in sp.tolist():
                if r[i] != c[i]:
                    edges.append((int(lo[i]), int(hi[i]), 1 if side[s0 + i][1] else 0))
            adj = [[] for _ in range(n)]
            for a, cc, fl in set(edges):
                adj[a].append((cc, fl)), adj[cc].append((a, fl))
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
            pha = np.array(ph, dtype=np.int64)
            keep = normal & (num != 0) & (pha[r] == pha[c])
            pos = np.nonzero(keep)[0]
            e_lo, e_hi, e_key, e_num, e_den, e_ord = lo[pos], hi[pos], k[pos], num[pos], den[pos], pos
            for i in sp.tolist():
                rr, cc_ = int(r[i]), int(c[i])
                re_, im_ = side[s0 + i]
                v = re_ if ph[rr] == ph[cc_] else (-im_ if ph[rr] else im_)
                if v:
                    s_lo.append(min(rr, cc_)), s_hi.append(max(rr, cc_)), s_key.append(int(k[i])), s_val.append(v), s_ord.append(i)
        if s_val:
            snum, sden = split_values(s_val, big)
            e_lo = np.concatenate([e_lo, np.array(s_lo, dtype=np.int64)])
            e_hi = np.concatenate([e_hi, np.array(s_hi, dtype=np.int64)])
            e_key = np.concatenate([e_key, np.array(s_key, dtype=np.int64)])
            e_num, e_den = np.concatenate([e_num, snum]), np.concatenate([e_den, sden])
            e_ord = np.concatenate([e_ord, np.array(s_ord, dtype=np.int64)])
        o = np.argsort(e_ord, kind="stable")
        return Block(b, n, names[b], e_lo[o], e_hi[o], e_key[o], e_num[o], e_den[o], big)

    if resume is None and not affine_only:
        # v5: the blocks made in threads (numpy releases the GIL in its sorts and copies), kept in block order
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=max(1, int(arg("--threads", "8")))) as ex:
            blocks = list(ex.map(make_block, range(nb)))
    mm = None  # (the memory maps of kentries' arrays are released)
    if resume is not None:
        if resume.get("format") != 2:
            raise SystemExit("kfr2 resumes only from its own state (format 2)")
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=max(1, int(arg("--threads", "8")))) as ex:  # v11: in threads (the residues)
            blocks = list(ex.map(lambda st_: Block(*st_), resume["blocks"]))
        resume["blocks"] = None
    note(f"blocks made real: {sum(len(B.lo) for B in blocks)} records, rows {sum(B.n for B in blocks)}")

    # ---- equalities (exact, sparse) and the observables
    ef_ = os.path.join(out, "kfr_erows.pkl")
    if resume is not None and os.path.exists(ef_):
        # v13: a resume reads the rows its first run pickled (SU(3) L12: the text parse is 12 min)
        with open(ef_, "rb") as fe_:
            E_rows = pickle.load(fe_)
        note(f"equality rows read from {ef_}")
    else:
        eq = {}
        for f in table(payload, "equalities"):
            eq.setdefault(int(f[0]), {})[int(f[1])] = qi(f[2])[0]
        E_rows = [eq[r] for r in sorted(eq)]
        del eq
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
        # kfr2: the result cached by the input's digest (SU(3) L12: ~40 min of dense mod-p rref, paid again at a resume)
        import hashlib
        hsh = hashlib.sha256()
        with open(fin, "rb") as f_:
            for chunk in iter(lambda: f_.read(1 << 24), b""):
                hsh.update(chunk)
        cache_f = os.path.join(out, f"nullmodp_{hsh.hexdigest()[:16]}.out")
        if os.path.exists(cache_f):
            import shutil
            shutil.copyfile(cache_f, fout)
            note(f"  nullmodp: cached result {cache_f}")
        else:
            r = subprocess.run([nullbin, fin, fout, arg("--threads", "8")], capture_output=True, text=True)
            note("  nullmodp: " + r.stderr.strip().replace("\n", "; "))
            if r.returncode:
                raise SystemExit("nullmodp failed")
            import shutil
            shutil.copyfile(fout, cache_f + ".tmp")
            os.replace(cache_f + ".tmp", cache_f)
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
    if affine_only:
        note("--affine-only: stop")
        return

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
        since = 0
        for B in blocks:
            if B.n == 0 or not len(B.lo):
                continue
            ent = B.lo * B.n + B.hi
            h = NPRNG.integers(0, m, size=B.n * B.n, dtype=np.int64)
            s = NPRNG.integers(1, P, size=B.n * B.n, dtype=np.int64)
            kl = kimg_lib()
            if kl is not None:
                kl.kimg_sketch(len(B.lo), B.lo.ctypes.data, B.hi.ctypes.data, B.key.ctypes.data, B.vp.ctypes.data, B.n,
                               h.ctypes.data, s.ctypes.data, K, P, S.ctypes.data)
            else:
                np.add.at(S, (h[ent], B.key), (B.vp * s[ent]) % P)
            # v4: every term is below 2^31, so int64 holds 2^32 of them; reduced every 2e9 records (kfr.py: after
            # every block, a pass over the whole m x K sketch each time)
            since += len(ent)
            if since >= 2_000_000_000:
                S %= P
                since = 0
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

    def probe(G, allowed, extra=None):
        """returns an exact direction (dict key -> Fraction) or None. extra (v19): block position -> row flags, rows
        whose entries must vanish besides those with a zero diagonal on V (the face found by the large-support
        route's SDP: the probe is then run again inside it)"""
        f = N.shape[1]
        # d_k = 0 outside the allowed keys: those rows of N; the observables
        Cz = np.vstack([N[~allowed], key_functionals_on_z([{k: modp(v) for k, v in cx.items()}, {k: modp(v) for k, v in cy.items()}])])
        Cz = Cz[np.any(Cz, axis=1)]
        R, piv = nullspace_rows(Cz)  # V in z coordinates: rows of R span V (k x f)
        if R.shape[0] == 0:
            return None, "empty"
        # propagate: rows whose diagonal vanishes on V
        tk = time.time()
        exact_conds = []  # exact key functionals (dicts key -> Fraction) imposed by zero diagonals
        zero_rows = set()
        v0 = R.shape[0]
        Zc = None  # v10: block position -> flags of its rows with a zero diagonal on V (the C route below)
        kl = kimg_lib()
        if kl is not None and "--py-propagate" not in sys.argv:
            # v10: no Python conditions. Each round: the rows with a zero diagonal on V (all found so far), their
            # entries' functionals on V sketched modulo p in C (a CountSketch over the entries, 2 dim V + 16 rows, fresh
            # random buckets and scalars each round), V cut to the sketch's null space; ends when the sketch vanishes
            # (every condition holds on V, checked with fresh randomness). kfr.py: a dict of Fractions per entry, per
            # probe (SU(3) L11: 437 of 730 s and the memory peak). The exact conditions are sketched later, in exact
            # arithmetic, only for a subspace not probed before.
            Zc = {bi_: f_.copy() for bi_, f_ in extra.items()} if extra else {}
            while True:
                Vk = matmul_mod(N, R.T.copy())
                vcur = Vk.shape[1]
                inV = np.any(Vk != 0, axis=1)
                inVu = np.ascontiguousarray(inV, dtype=np.uint8)
                Vk_c = np.ascontiguousarray(Vk, dtype=np.int64)
                m_sk = 2 * vcur + 16
                Sk = np.zeros((m_sk, vcur), dtype=np.uint64)
                # 2026-12-02, kfr2w5: the blocks in threads (the C calls release the GIL). One thread before:
                # "probe: propagate" was the largest step of SU(4) L11's stage 1 once the solver was threaded (188 of
                # 862 s). (1) per block, in threads: the rows hit by V and the diagonal functionals; (2) in block order,
                # on this thread: the zero-row flags, and for the blocks with active rows the random buckets and
                # scalars, drawn in the order they were drawn before (the same stream); (3) their sketches in threads,
                # a batch of blocks at a time, each into its own array, summed (the sketch is a sum modulo P: the same
                # residues whatever the order). --propagate-threads T (default min(threads, 16); 1: as before).
                tkp_ = time.time()
                thp_ = max(1, int(arg("--propagate-threads", str(min(16, max(1, int(arg("--threads", "8"))))))))
                Pu_ = np.uint64(P)

                def diag_one(bi):
                    B = blocks[bi]
                    if B.n == 0 or not len(B.lo):
                        return None
                    hit = np.zeros(B.n, dtype=np.uint8)
                    if not kl.kimg_rowhit(len(B.lo), B.lo.ctypes.data, B.hi.ctypes.data, B.key.ctypes.data,
                                          inVu.ctypes.data, hit.ctypes.data):
                        return None
                    # v11: the diagonal functionals in C too (records x dim V products; kfr.py's numpy temporaries
                    # are records x dim V int64, several times)
                    Dgu = np.zeros((B.n, vcur), dtype=np.uint64)
                    kl.kimg_diag(len(B.lo), B.lo.ctypes.data, B.hi.ctypes.data, B.key.ctypes.data, B.vp.ctypes.data,
                                 inVu.ctypes.data, Vk_c.ctypes.data, vcur, Dgu.ctypes.data)
                    Dgu = (Dgu & Pu_) + (Dgu >> np.uint64(31))
                    Dgu = (Dgu & Pu_) + (Dgu >> np.uint64(31))
                    Dgu[Dgu >= Pu_] -= Pu_
                    return hit, ~np.any(Dgu, axis=1)

                from concurrent.futures import ThreadPoolExecutor as TPEp_  # (a name of this function's own: main's is bound later)
                with TPEp_(max_workers=thp_) as ex_:
                    resA_ = list(ex_.map(diag_one, range(len(blocks))))
                    acts_ = []
                    for bi, r_ in enumerate(resA_):
                        if r_ is None:
                            continue
                        hit, zero_ = r_
                        rf = Zc.get(bi)
                        if rf is None:
                            rf = Zc[bi] = np.zeros(blocks[bi].n, dtype=np.uint8)
                        rf[zero_] = 1
                        act = np.ascontiguousarray(rf & hit)
                        if act.any():
                            acts_.append((bi, act))
                    del resA_
                    for b0_ in range(0, len(acts_), thp_):
                        grp_ = acts_[b0_:b0_ + thp_]
                        draws_ = []
                        for bi, act in grp_:
                            B = blocks[bi]
                            hb = NPRNG2.integers(0, m_sk, size=B.n * B.n, dtype=np.int32)
                            sb = NPRNG2.integers(1, P, size=B.n * B.n, dtype=np.int64)
                            draws_.append((hb, sb))

                        def sk_one(k_):
                            bi, act = grp_[k_]
                            B = blocks[bi]
                            hb, sb = draws_[k_]
                            S1 = np.zeros((m_sk, vcur), dtype=np.uint64)
                            kl.kimg_cond_sketch(len(B.lo), B.lo.ctypes.data, B.hi.ctypes.data, B.key.ctypes.data, B.vp.ctypes.data,
                                                B.n, inVu.ctypes.data, act.ctypes.data, hb.ctypes.data, sb.ctypes.data,
                                                Vk_c.ctypes.data, vcur, S1.ctypes.data)
                            return S1

                        for S1 in ex_.map(sk_one, range(len(grp_))):
                            Sk += S1  # (each below 2^32)
                        Sk = (Sk & Pu_) + (Sk >> np.uint64(31))
                        del draws_
                tick("propagate: the blocks (rows hit, diagonals, sketches)", tkp_)
                Pu = np.uint64(P)
                Sk = (Sk & Pu) + (Sk >> np.uint64(31))
                Sk = (Sk & Pu) + (Sk >> np.uint64(31))
                Sk[Sk >= Pu] -= Pu
                A = Sk.astype(np.int64)
                if not A.any():
                    break
                Ra, _ = nullspace_rows(A)
                if Ra.shape[0] == 0:
                    return None, f"conditions leave nothing ({sum(int(rf.sum()) for rf in Zc.values())} zero rows)"
                R = matmul_mod(Ra, R)
                Rr, rk = nm(R).rref()
                R = to_np(Rr)[:rk]
        while Zc is None:
            Vk = matmul_mod(N, R.T.copy())  # K x v: the basis in key space
            inV = np.any(Vk != 0, axis=1)  # keys where some vector of V is nonzero: only their records matter on V
            inVu = np.ascontiguousarray(inV, dtype=np.uint8)
            new = []
            for B in blocks:
                if B.n == 0 or not len(B.lo):
                    continue
                kl = kimg_lib()
                hit = None
                if kl is not None:
                    # v6: the rows with a record on V marked by one C scan of the block (kfr.py: every zero row's
                    # records looked up through the block's row index)
                    hit = np.zeros(B.n, dtype=np.uint8)
                    if not kl.kimg_rowhit(len(B.lo), B.lo.ctypes.data, B.hi.ctypes.data, B.key.ctypes.data,
                                          inVu.ctypes.data, hit.ctypes.data):
                        continue
                elif not inV[B.key].any():
                    continue
                dsel = B.diag()
                # diagonal entries as functionals on V: sum vp * Vk[key]
                Dg = np.zeros((B.n, Vk.shape[1]), dtype=np.int64)
                np.add.at(Dg, B.lo[dsel], (B.vp[dsel][:, None] * Vk[B.key[dsel]]) % P)
                Dg %= P
                zr = [i for i in np.nonzero(~np.any(Dg, axis=1))[0].tolist() if (B.b, i) not in zero_rows]
                recs_of = None
                if hit is not None:
                    for i in zr:
                        if not hit[i]:
                            zero_rows.add((B.b, i))  # no record on V in the row
                    zr = [i for i in zr if hit[i]]
                    recs_of = rows_records(B, zr, inVu) if zr else {}
                for i in zr:
                    if True:
                        # does the row touch V at all?
                        if recs_of is not None:
                            sel = recs_of[i]
                        else:
                            sel = B.row_records(i)
                            sel = sel[inV[B.key[sel]]]
                        if len(sel) == 0:
                            zero_rows.add((B.b, i))
                            continue
                        zero_rows.add((B.b, i))
                        ents = {}
                        for t, val in zip(sel.tolist(), B.exact(sel)):
                            j = int(B.hi[t]) if int(B.lo[t]) == i else int(B.lo[t])
                            ents.setdefault(j, {})
                            ents[j][int(B.key[t])] = ents[j].get(int(B.key[t]), 0) + val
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
        support = np.nonzero(np.any(Vk != 0, axis=1))[0].tolist()
        tk = tick("probe: propagate", tk)
        # v3: the repeat check before the exact rows are built (kfr.py built them, then returned the same)
        sig = hash(np.ascontiguousarray(R).tobytes())  # the subspace's canonical (reduced echelon) basis mod p
        if sig in seen_none:
            return None, f"{v}-dim, support {len(support)}: the same subspace as a probe above (none)"
        if "--probe-dry" in sys.argv:  # v11: a survey of the grades: the subspace's size after the propagation, no probe
            return None, f"{v}-dim (from {v0}), support {len(support)}: dry run, not probed"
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
        sarr = np.array(support, dtype=np.int64)
        colmap = -np.ones(K, dtype=np.int64)
        colmap[sarr] = np.arange(len(support))

        def cond_rows(mult):
            """v10: the exact conditions of the zero rows (Zc) on the support, as mult * (2 (v0 - v) + 16) random
            combinations (an exact CountSketch over the entries, libkimg): the vectors on the support that satisfy
            the other rows form a space of dimension at most v0, the conditions cut it to V (dimension v), so their
            rank there is at most v0 - v"""
            import ctypes
            ns = len(support)
            m_ex = mult * (2 * (v0 - v) + 16)
            g = kl.kimg_gacc_new(m_ex, ns)
            for bi, rf in Zc.items():
                B = blocks[bi]
                if not rf.any():
                    continue
                hbx = NPRNG2.integers(0, m_ex, size=B.n * B.n, dtype=np.int32)
                sbx = NPRNG2.integers(1, 1 << 20, size=B.n * B.n, dtype=np.int64)
                bt = B.bigtext()
                rc = kl.kimg_cond_exact(g, len(B.lo), B.lo.ctypes.data, B.hi.ctypes.data, B.key.ctypes.data,
                                        B.num.ctypes.data, B.den.ctypes.data, len(B.big), bt, B.n, colmap.ctypes.data,
                                        rf.ctypes.data, hbx.ctypes.data, sbx.ctypes.data)
                if rc:
                    raise SystemExit(f"kimg_cond_exact failed ({rc}) on block {B.b}")
            ptr = kl.kimg_gacc_text(g)
            toks = ctypes.string_at(ptr).decode().split("\n")
            kl.kimg_free(ptr)
            kl.kimg_gacc_free(g)
            out_ = []
            for b_ in range(m_ex):
                rowd = {}
                for c_ in range(ns):
                    tk_ = toks[b_ * ns + c_]
                    if tk_ != "0 1":
                        a_, d_ = tk_.split(" ")
                        rowd[support[c_]] = Fraction._from_coprime_ints(int(a_, 16), int(d_, 16))
                if rowd:
                    out_.append(rowd)
            return out_

        rows_base = rows
        if Zc and v0 > v:
            rows = rows_base + cond_rows(1)
        exact_max = int(arg("--exact-support", "2500"))

        def c_images(vecs_, S_, Vmask=None, anymask=False):
            """v19: the exact images of the integer vectors vecs_ (over the support, scales S_) in C, as the exact route
            makes them. Vmask: the same basis modulo P (K x v); an image that vanishes modulo P is set to zero (a
            basis known to a number of bits only leaves rounding noise there)"""
            import ctypes
            from concurrent.futures import ThreadPoolExecutor
            kl_ = kimg_lib()
            ns_, v_ = len(support), len(vecs_)
            btxt = [f"{ns_} {v_}"]
            for i in range(ns_):
                btxt += [hx(vecs_[t_][i]) for t_ in range(v_)]
            btxt += [hx(x_) for x_ in S_]
            hb = kl_.kimg_basis(("\n".join(btxt) + "\n").encode())
            del btxt
            if not hb:
                raise SystemExit("kimg_basis failed (large-support route)")
            cm_ptr = colmap.ctypes.data
            Vm_c = None if Vmask is None else np.ascontiguousarray(Vmask, dtype=np.int64)

            def one(B):
                if B.n == 0 or not len(B.lo):
                    return None
                m_ = len(B.lo)
                if kl_.kimg_count(m_, B.key.ctypes.data, cm_ptr) == 0:
                    return None
                outa = np.zeros((B.n, B.n, v_))
                anyz = ctypes.c_int64(0)
                bt = B.bigtext()
                rc = kl_.kimg_block(hb, B.n, m_, B.lo.ctypes.data, B.hi.ctypes.data, B.key.ctypes.data, B.num.ctypes.data,
                                    B.den.ctypes.data, cm_ptr, len(B.big), bt, outa.ctypes.data, ctypes.byref(anyz))
                if rc:
                    raise SystemExit(f"kimg_block failed ({rc}) on block {B.b}")
                if not anyz.value:
                    return None
                if Vm_c is not None:
                    mk = np.zeros((B.n, B.n, v_), dtype=np.uint8)
                    rc = kl_.kimg_pmask(B.n, v_, m_, B.lo.ctypes.data, B.hi.ctypes.data, B.key.ctypes.data,
                                        B.vp.ctypes.data, cm_ptr, Vm_c.ctypes.data, P, mk.ctypes.data)
                    if rc:
                        raise SystemExit(f"kimg_pmask failed ({rc}) on block {B.b}")
                    if anymask:  # the vectors are combinations of Vmask's: an entry is zero when it is zero on all of V
                        outa[~mk.any(axis=2)] = 0.0
                    else:
                        outa[mk == 0] = 0.0
                    # an image that is exactly zero for one vector only is left as rounding noise (2^-Kb of the block's
                    # scale: 1e-309 at 1024 bits, a denormal that stops SDPA-DD's reader): below 2^-200 of the block's
                    # largest image is zero for the solver (double-double carries 2^-106)
                    amax_ = float(np.abs(outa).max())
                    if amax_ > 0:
                        outa[np.abs(outa) < amax_ * 2.0 ** -200] = 0.0
                mask = np.any(outa != 0, axis=2)
                live = np.nonzero(mask.any(axis=1))[0]
                if not len(live):
                    return None
                return (B, [int(i) for i in live], np.ascontiguousarray(np.transpose(outa[np.ix_(live, live)], (2, 0, 1))))

            with ThreadPoolExecutor(max_workers=max(1, int(arg("--threads", "8")))) as ex:
                res_ = [r_ for r_ in ex.map(one, blocks) if r_ is not None]
            kl_.kimg_basis_free(hb)
            return res_

        def hp_route():
            """v19: the probe on a support beyond --exact-support, without the exact basis (SU(3) L12, 2g >= 12: 49
            vectors on 15,643 keys with ~5e5-bit entries) and without a float64 basis (no singular gap there: kfr.py's
            route decides nothing). libkhp: the system's rank profile modulo 2^61 - 1; the reduced-echelon basis to
            --hp-bits bits (LU in arb midpoints at --hp-prec bits, doubled until the refinement with exact residuals
            contracts); its images exactly in libkimg, the zeros from the basis modulo P; SDPA-DD as the exact route.
            Rows with a zero diagonal at the optimum: the probe again inside that face (extra). Otherwise the
            coefficients rounded as run_probe's, ONE exact vector of V by Dixon lifting, every row of the system
            checked on it modulo two primes, and run_probe's exact acceptance (accept_direction)."""
            import ctypes
            import math
            kh = khp_lib()
            ns = len(support)
            th = max(1, int(arg("--threads", "8")))
            tk_ = time.time()
            nmax = int(arg("--num-max-vars", "0"))
            if nmax and v > nmax:
                UNDECIDED[G] = f"{v}-dim on {ns} keys: not probed (its SDP has more than --num-max-vars {nmax} variables)"
                return None, f"{v}-dim, support {ns} > --exact-support {exact_max}: not probed (--num-max-vars {nmax})"
            rows_h, h, chk, rank = rows, None, None, -1
            for mult in (1, 4):
                if mult == 4:
                    if not (Zc and v0 > v):
                        break
                    note(f"  probe 2g >= {G}: {ns - rank} free columns, mod p {v}: the conditions sketched again, larger")
                    rows_h = rows_base + cond_rows(4)
                h = kh.khp_new(len(rows_h), ns, th)
                chk = []
                for i, r in enumerate(rows_h):
                    den = 1
                    for vv in r.values():
                        den = _lcm(den, vv.denominator)
                    vals_ = [int(vv * den) for vv in r.values()]
                    g_ = 0
                    for x_ in vals_:
                        g_ = math.gcd(g_, x_)
                    if g_ > 1:
                        vals_ = [x_ // g_ for x_ in vals_]
                    cols_ = np.fromiter((col[k] for k in r), dtype=np.int64, count=len(r))
                    try:
                        va = np.array(vals_, dtype=np.int64)
                        rc = kh.khp_row(h, i, len(vals_), cols_.ctypes.data, va.ctypes.data)
                        chk.append((cols_, va % P2, va % P))
                    except OverflowError:
                        rc = kh.khp_row_hex(h, i, "".join(f"{c_} {hx(x_)}\n" for c_, x_ in zip(cols_.tolist(), vals_)).encode())
                        chk.append((cols_, np.array([x_ % P2 for x_ in vals_], dtype=np.int64),
                                    np.array([x_ % P for x_ in vals_], dtype=np.int64)))
                    if rc:
                        raise SystemExit(f"libkhp: row {i} refused ({rc})")
                rank = int(kh.khp_profile(h))
                if rank < 0:
                    raise SystemExit(f"khp_profile failed ({rank})")
                if ns - rank == v:
                    break
                kh.khp_free(h)
                h = None
            if h is None:
                note(f"  probe 2g >= {G}: the system has {ns - rank} free columns, mod p {v} (support {ns}): skipped")
                UNDECIDED[G] = f"{v}-dim on {ns} keys: dimension mismatch ({ns - rank} over the 61-bit prime)"
                return None, "dimension mismatch"
            piv = np.zeros(max(rank, 1), dtype=np.int64)
            fre = np.zeros(max(v, 1), dtype=np.int64)
            rsel = np.zeros(max(rank, 1), dtype=np.int64)
            kh.khp_get(h, piv.ctypes.data, fre.ctypes.data, rsel.ctypes.data)
            kh.khp_drop_rows(h)
            if hasattr(kh, "khp_time") and time.time() - tk_ > 30:
                note(f"  probe 2g >= {G}: system of {len(rows_h)} rows on {ns} keys, rank {rank}: profile modulo p {kh.khp_time(h, 0):.0f} s "
                     f"of {time.time() - tk_:.0f} s")
            tk_ = tick("hp: the system and its rank profile", tk_)
            Kb = int(arg("--hp-bits", "1024"))
            w = int(arg("--hp-prec", "384"))
            info = (ctypes.c_double * 8)()
            st = 0
            if rank:
                st = 1
                for _try in range(5):
                    st = kh.khp_basis(h, w, Kb, 400, info)
                    note(f"  probe 2g >= {G}: basis of {v} vectors on {ns} keys to {Kb} bits: LU ({rank} x {rank}) at {w} bits "
                         f"{info[5]:.0f} s, {int(info[1])} refinements {info[6]:.0f} s, residual {int(info[2])} -> "
                         f"{int(info[3])} bits (first gain {int(info[4])}), last correction {int(info[7])} bits, status {st}")
                    if st == 0 and info[7] <= 2:
                        break
                    st = st or 1
                    w *= 2
            tk_ = tick("hp: the basis (LU, refinement)", tk_)
            if st != 0:
                kh.khp_free(h)
                UNDECIDED[G] = f"{v}-dim on {ns} keys: no basis (LU up to {w // 2} bits does not contract)"
                return None, "no basis at the precisions tried"
            vecs = []
            for t in range(v):
                vec_ = [0] * ns
                vec_[int(fre[t])] = 1 << Kb
                if rank:
                    ptr = kh.khp_basis_col(h, t)
                    toks = ctypes.string_at(ptr).decode().split("\n")
                    kh.khp_text_free(ptr)
                    for i in range(rank):
                        vec_[int(piv[i])] = int(toks[i], 16)
                vecs.append(vec_)
            S_t = [max(abs(x_) for x_ in vec_) for vec_ in vecs]
            if rank and hasattr(kh, "khp_drop_lu"):
                kh.khp_drop_lu(h)
            mbits = max(0, max(int(S_).bit_length() for S_ in S_t) - Kb - 1)  # log2 of the largest entry of the echelon basis
            # the same reduced-echelon basis modulo P (identity on the free columns): the zero pattern of the images
            fk = [support[int(c_)] for c_ in fre[:v]]
            try:
                Ti = to_np(nm(np.ascontiguousarray(Vk[fk])).inv())
            except Exception:
                kh.khp_free(h)
                UNDECIDED[G] = f"{v}-dim on {ns} keys: the free columns are dependent modulo P"
                return None, "free columns dependent modulo P"
            Vkf = matmul_mod(Vk, Ti)
            # an orthonormal basis in fixed point: SDPA-DD does not converge on the echelon vectors of a large subspace
            # (SU(3) L10, 211 vectors: pdINF at iteration 19).
            # 2026-12-02, kfr2w4, --orth chol (default): the same basis (Gram-Schmidt in the given order =
            # the Cholesky factor of the Gram matrix) by matrix products: the vectors cut to --orth-bits bits (640), their
            # Gram matrix by FLINT (threads), its Cholesky factor and that one's inverse in integers with 64 guard bits,
            # Q = L^-1 U by FLINT, twice; the images from Q cut to --image-bits bits (320). Before (--orth mgs): modified
            # Gram-Schmidt, twice, on Python integers of Kb = 1,024 bits, one thread: SU(4) L10, 259-296 vectors on 7,248
            # keys, with the images at 1,024 bits ~520-700 s a probe, 53 % of the reduction.
            one_ = 1 << Kb
            if arg("--orth", "chol") == "mgs":
                U_ = [np.array([(x_ << Kb) // S_ for x_ in vec_], dtype=object) for vec_, S_ in zip(vecs, S_t)]
                Qf, lost = [], 0
                for u_ in U_:
                    n0 = math.isqrt(int((u_ * u_).sum()))
                    for _rep in range(2):
                        for q_ in Qf:
                            c_ = int((u_ * q_).sum()) >> Kb
                            if c_:
                                u_ = u_ - ((q_ * c_) >> Kb)
                    n1 = math.isqrt(int((u_ * u_).sum()))
                    lost = max(lost, n0.bit_length() - n1.bit_length())
                    if n1 == 0 or Kb - lost < 200:
                        kh.khp_free(h)
                        UNDECIDED[G] = f"{v}-dim on {ns} keys: the basis to {Kb} bits loses {lost} bits in the orthogonalization (raise --hp-bits)"
                        return None, "basis too coarse for the orthogonalization"
                    Qf.append((u_ * one_) // n1)
                del U_
                Qi = [[int(x_) for x_ in q_] for q_ in Qf]
                mats = c_images(Qi, [one_] * v, Vkf, anymask=True)
            else:
                Kw = min(Kb, int(arg("--orth-bits", "640")))
                Ki = min(Kw, int(arg("--image-bits", "320")))
                gb = 64
                Um = flint.fmpz_mat([[((x_ << Kb) // S_) >> (Kb - Kw) for x_ in vec_] for vec_, S_ in zip(vecs, S_t)])
                del vecs  # (kfr2w5: 1,024-bit integers, v x keys of them, not read again on this route)
                lost, bad = 0, False
                for _rep in range(2):
                    Gm = (Um * Um.transpose()).tolist()          # scale 2^(2 Kw), exact
                    Gi = [[int(Gm[i_][j_]) << (2 * gb) for j_ in range(i_ + 1)] for i_ in range(v)]
                    del Gm
                    # Cholesky, L L^T = G, L at scale 2^(Kw + gb)
                    Lc = [[0] * v for _ in range(v)]
                    for i_ in range(v):
                        Li_ = Lc[i_]
                        for j_ in range(i_):
                            Lj_ = Lc[j_]
                            s_ = Gi[i_][j_]
                            for k_ in range(j_):
                                s_ -= Li_[k_] * Lj_[k_]
                            Li_[j_] = s_ // Lj_[j_]
                        s_ = Gi[i_][i_]
                        for k_ in range(i_):
                            s_ -= Li_[k_] * Li_[k_]
                        if s_ <= 0:
                            bad = True
                            break
                        Li_[i_] = math.isqrt(s_)
                        if _rep == 0:
                            lost = max(lost, math.isqrt(Gi[i_][i_]).bit_length() - Li_[i_].bit_length())
                    if bad or Kw - lost < 200:
                        break
                    # its inverse (lower triangular), scale 2^(Kw + gb): M L = 1
                    sc_ = 1 << (2 * (Kw + gb))
                    Mi = [[0] * v for _ in range(v)]
                    for i_ in range(v):
                        Mrow = Mi[i_]
                        Li_ = Lc[i_]
                        Mrow[i_] = sc_ // Li_[i_]
                        for j_ in range(i_):
                            s_ = 0
                            for k_ in range(j_, i_):
                                s_ += Li_[k_] * Mi[k_][j_]
                            Mrow[j_] = -(s_ // Li_[i_])
                    Um = flint.fmpz_mat(Mi) * Um                 # scale 2^(Kw + gb + Kw)
                    del Mi, Lc, Gi
                    Um = flint.fmpz_mat([[int(x_) >> (Kw + gb) for x_ in row_] for row_ in Um.tolist()])
                if bad or Kw - lost < 200:
                    kh.khp_free(h)
                    UNDECIDED[G] = f"{v}-dim on {ns} keys: the basis cut to {Kw} bits loses {lost} bits in the orthogonalization (raise --orth-bits / --hp-bits)"
                    return None, "basis too coarse for the orthogonalization"
                Qi = [[int(x_) for x_ in row_] for row_ in Um.tolist()]   # orthonormal rows, scale 2^Kw (for the direction)
                del Um
                mats = c_images([[x_ >> (Kw - Ki) for x_ in row_] for row_ in Qi], [1 << Ki] * v, Vkf, anymask=True)
            tk_ = tick("hp: orthonormal basis and images", tk_)
            if not mats:
                kh.khp_free(h)
                seen_none.add(sig)
                return None, f"{v}-dim, support {ns}, no block"
            probe_no[0] += 1
            no = probe_no[0]
            phase, value, x = sdpa_probe([Mf for (_b, _l, Mf) in mats], os.path.join(out, f"probe{no}_hp.dat-s"), sdpa)
            tk_ = tick("hp: SDPA", tk_)
            if value is None:
                kh.khp_free(h)
                UNDECIDED[G] = f"{v}-dim on {ns} keys: the SDPA output cannot be read"
                return None, "cannot read the SDPA output"
            note(f"  probe {no} (orthonormal basis to {Kb} bits; echelon entries to 2^{mbits}, {lost} bits lost): {v} variables, "
                 f"support {ns}, {len(mats)} blocks, {phase}, value {value:.6e}")
            if phase == "pdOPT" and value < 1e-6:
                kh.khp_free(h)
                seen_none.add(sig)
                return None, f"{v}-dim (basis to {Kb} bits), support {ns}, {len(mats)} blocks, value {value:.3e}"
            # SU(4) runs, --any-phase: a probe that stopped without a phase (SU(4) L10, 2g >= 2: Cholesky failure at
            # iteration 19 with primal -0.99999997 / dual -1.0000003, "noINFO") is still followed: its face and the exact
            # vector are tested exactly as for pdFEAS
            if (phase not in ("pdOPT", "pdFEAS") and "--any-phase" not in sys.argv) or value < 0.5:
                # neither a direction (value 1) nor none (value 0 at the optimum): the solver did not converge
                kh.khp_free(h)
                seen_none.add(sig)
                UNDECIDED[G] = f"{v}-dim on {ns} keys: SDPA-DD ended {phase} with value {value:.3e}"
                return None, f"{v}-dim, support {ns}, {len(mats)} blocks: SDPA-DD ended {phase}, value {value:.3e}: NOT decided"
            # the face: rows whose diagonal vanishes at x (run_probe's rule) and is not zero on all of V
            pos_of = {id(B_): bi_ for bi_, B_ in enumerate(blocks)}
            newz, nfresh = {}, 0
            ratios_ = []  # SU(4) runs: the scaled diagonals at the optimum, relative to their block's largest
            for (B, live, Mf) in mats:
                dmax = np.abs(np.einsum("tii->ti", Mf)).max(axis=0)
                dmax[dmax == 0] = 1.0
                X = np.einsum("t,tij->ij", x, Mf) / np.sqrt(np.outer(dmax, dmax))
                dg = np.diag(X)
                top = max(dg.max(), 1e-300)
                ratios_.extend((np.maximum(dg, 1e-40) / top).tolist())
                zi = [live[i] for i in range(len(live)) if dg[i] <= ZERO_DIAG * top]
                if zi:
                    bi_ = pos_of[id(B)]
                    fl = Zc[bi_].copy() if bi_ in Zc else np.zeros(B.n, dtype=np.uint8)
                    fresh = [i for i in zi if not fl[i]]
                    if fresh:
                        fl[np.array(fresh, dtype=np.int64)] = 1
                        newz[bi_] = fl
                        nfresh += len(fresh)
            hh_ = np.histogram(np.log10(np.array(ratios_)), bins=np.arange(-41, 2))
            note(f"  probe {no}: diagonal / block's largest at the optimum, log10 histogram (bin: rows) " +
                 " ".join(f"{int(e_)}:{c_}" for e_, c_ in zip(hh_[1][:-1], hh_[0]) if c_) + f"; zero rule {ZERO_DIAG:.0e}")
            if newz:
                kh.khp_free(h)
                ex2 = {bi_: f_.copy() for bi_, f_ in Zc.items()}
                ex2.update(newz)
                note(f"  probe {no}: {nfresh} rows in {len(newz)} blocks have a zero diagonal at the optimum: the probe "
                     f"again inside that face")
                d2, why2 = probe(G, allowed, extra=ex2)
                if d2 is None:
                    seen_none.add(sig)
                    if G not in UNDECIDED:
                        UNDECIDED[G] = (f"{v}-dim on {ns} keys: the SDP's value is {value:.3e}, no direction inside the "
                                        f"face of its optimum ({why2})")
                return d2, why2
            # the direction. d = sum_s x_s Q_s with x the solver's doubles taken as exact; its values on the free columns
            # (its coordinates on the echelon basis) are known as well as the basis is, and are rounded to 96 bits
            # beyond the echelon basis' largest entry: the exact vector of V with those values is within 2^-90 of d.
            # A second candidate, if that one is not PSD: these coordinates on the vectors scaled to largest entry 1,
            # rounded to denominators <= 10^6 (run_probe's rounding).
            xq = [Fraction(float(x[s_])) for s_ in range(v)]
            Lx = 1
            for q in xq:
                Lx = _lcm(Lx, q.denominator)
            xn = [int(q * Lx) for q in xq]
            fidx = [int(fre[t]) for t in range(v)]
            cst = [sum(xn[s_] * Qi[s_][f_] for s_ in range(v)) for f_ in fidx]
            cmx = max(abs(c_) for c_ in cst) or 1
            Bb = 96 + mbits + v.bit_length()
            cands = [("96 bits", [((c_ << Bb) + (cmx >> 1)) // cmx for c_ in cst])]
            sbl = [int(S_).bit_length() for S_ in S_t]
            beta = np.array([float(Fraction(cst[t], cmx)) * math.ldexp(1.0, min(sbl[t] - Kb, 1000)) for t in range(v)])
            if np.isfinite(beta).all() and np.abs(beta).max() > 0:
                beta = beta / np.abs(beta).max()
                coeffs = [Fraction(float(b_)).limit_denominator(10 ** 6) for b_ in beta]
                L_ = 1
                for q in coeffs:
                    L_ = _lcm(L_, q.denominator)
                emax = max(sbl)
                cands.append(("denominators <= 10^6", [int(q * L_) << (emax - sbl[t]) for t, q in enumerate(coeffs)]))
            d, ok = None, False
            for cname, cint in cands:
                g_ = 0
                for c_ in cint:
                    g_ = math.gcd(g_, c_)
                if g_ == 0:
                    continue
                cint = [c_ // g_ for c_ in cint]
                dz = [flint.fmpz(0)] * ns
                if rank:
                    info2 = (ctypes.c_double * 8)()
                    rc = kh.khp_solve(h, ("\n".join(hx(c_) for c_ in cint) + "\n").encode(), info2)
                    note(f"  probe {no}: one exact vector by Dixon lifting ({cname}): {int(info2[0])} steps (cap {int(info2[6])}), "
                         f"denominator {int(info2[2])} bits, numerators to {int(info2[3])} bits, {info2[4]:.0f} + "
                         f"{info2[5]:.0f} s, {int(info2[7])} retries, status {rc}")
                    if rc:
                        kh.khp_free(h)
                        UNDECIDED[G] = f"{v}-dim on {ns} keys: the SDP's value is {value:.3e}; the exact vector failed ({rc})"
                        seen_none.add(sig)
                        return None, "exact vector failed"
                    Dn = flint.fmpz(int(kh.khp_sol_hex(h, -1).decode(), 16))
                    for i in range(rank):
                        dz[int(piv[i])] = flint.fmpz(int(kh.khp_sol_hex(h, i).decode(), 16))
                    for t in range(v):
                        dz[int(fre[t])] = flint.fmpz(cint[t]) * Dn
                else:
                    for t in range(v):
                        dz[int(fre[t])] = flint.fmpz(cint[t])
                gz = flint.fmpz(0)
                for x_ in dz:
                    if x_ != 0:
                        gz = zgcd(gz, x_)
                dints = [int(x_ // gz) if x_ != 0 else 0 for x_ in dz]
                del dz
                for pm_, which in ((P2, 1), (P, 2)):
                    dm = np.array([x_ % pm_ for x_ in dints], dtype=np.int64)
                    for ri_, ck_ in enumerate(chk):
                        if int(((ck_[which] * dm[ck_[0]]) % pm_).sum() % pm_):
                            raise SystemExit(f"large-support route: the exact vector fails row {ri_} of the system modulo {pm_}")
                d = {support[i]: Fraction(x_) for i, x_ in enumerate(dints) if x_}
                note(f"  probe {no}: direction on {len(d)} keys, integer entries up to "
                     f"{max((abs(x_).bit_length() for x_ in dints), default=0)} bits")
                del dints
                tk_ = tick("hp: the exact vector", tk_)
                ok = accept_direction(d, mats)
                tk_ = tick("hp: acceptance", tk_)
                if ok:
                    break
                note(f"  probe {no}: the direction rounded to {cname} is not exactly PSD")
            kh.khp_free(h)
            if ok:
                return d, f"{v}-dim (basis to {Kb} bits), support {ns}, {len(mats)} blocks"
            UNDECIDED[G] = f"{v}-dim on {ns} keys: the SDP's value is {value:.3e} but the rounded direction is not PSD"
            seen_none.add(sig)
            return None, "numerical direction not confirmed"
        if len(support) <= exact_max:
            # ---- exact basis (FLINT: reduced echelon form, primitive integer vectors) and EXACT images F_b(d_t), as the
            # engine (a float basis cancels catastrophically: SU(3) L10 at 2g >= 14 the support's rows have singular
            # values down to 4e-10, and a numerical basis misses the direction)
            # null space over Q: denominators cleared row by row (kfr.py's Ai), as sparse integer rows
            tk = tick("probe: exact rows", tk)
            srows = []
            for r in rows:
                den = 1
                for vv in r.values():
                    den = _lcm(den, vv.denominator)
                srows.append({col[k]: int(vv * den) for k, vv in r.items()})
            vecs = nullspace_sparse(srows, len(support), note) if len(support) >= 40 else None
            if vecs is None:
                if len(support) >= 40:
                    fallback_note(f"probe null space on {len(support)} keys by the rational echelon form")
                Ai = flint.fmpz_mat(len(srows), len(support))
                for i, r in enumerate(srows):
                    for c_, x_ in r.items():
                        Ai[i, c_] = x_
                vecs = nullspace_q(Ai)
                del Ai
            del srows
            if len(vecs) != v and Zc and v0 > v:
                # v10: the exact sketch of the conditions may have lost rank: once more with four times the rows
                note(f"  probe 2g >= {G}: exact dimension {len(vecs)}, mod p {v}: the conditions sketched again, larger")
                rows = rows_base + cond_rows(4)
                srows = []
                for r in rows:
                    den = 1
                    for vv in r.values():
                        den = _lcm(den, vv.denominator)
                    srows.append({col[k]: int(vv * den) for k, vv in r.items()})
                vecs = nullspace_sparse(srows, len(support), note) if len(support) >= 40 else None
                if vecs is None:
                    Ai = flint.fmpz_mat(len(srows), len(support))
                    for i, r in enumerate(srows):
                        for c_, x_ in r.items():
                            Ai[i, c_] = x_
                    vecs = nullspace_q(Ai)
                    del Ai
                del srows
            tk = tick("probe: exact null space", tk)
            if len(vecs) != v:
                note(f"  probe 2g >= {G}: the exact subspace has dimension {len(vecs)}, mod p {v} (support {len(support)}): skipped")
                return None, "dimension mismatch"
            S_t = [max(abs(x) for x in vec_) for vec_ in vecs]  # each vector scaled to max |entry| 1
            mats = []  # per block: (B, live rows, float matrices v x n x n from EXACT images)
            kl = kimg_lib()
            if kl is None:
                basis = [{support[i]: Fraction(x, S_t[j]) for i, x in enumerate(vec_) if x} for j, vec_ in enumerate(vecs)]
            else:  # v16: the C routes work from the integer vectors (a Fraction per entry is a gcd of two huge integers)
                basis = [None] * len(vecs)
                note(f"  probe 2g >= {G}: exact basis of {v} vectors on {len(support)} keys, entries up to "
                     f"{max(int(x).bit_length() for x in S_t)} bits")
            if kl is not None:
                # v3: the exact images and their correctly rounded floats in C (libkimg: GMP sums over the block's
                # records in place, blocks in threads); the entries kept are the nonzero images (kfr.py: nonzero mod p)
                import ctypes
                from concurrent.futures import ThreadPoolExecutor
                ns = len(support)
                btxt = [f"{ns} {v}"]
                for i in range(ns):
                    btxt += [hx(vecs[t_][i]) for t_ in range(v)]
                btxt += [hx(x) for x in S_t]
                hb = kl.kimg_basis(("\n".join(btxt) + "\n").encode())
                del btxt
                if not hb:
                    raise SystemExit("kimg_basis failed")
                cm_ptr = colmap.ctypes.data

                def one(B):
                    if B.n == 0 or not len(B.lo):
                        return None
                    m_ = len(B.lo)
                    if kl.kimg_count(m_, B.key.ctypes.data, cm_ptr) == 0:
                        return None
                    outa = np.zeros((B.n, B.n, v))
                    anyz = ctypes.c_int64(0)
                    bt = B.bigtext()
                    rc = kl.kimg_block(hb, B.n, m_, B.lo.ctypes.data, B.hi.ctypes.data, B.key.ctypes.data, B.num.ctypes.data,
                                       B.den.ctypes.data, cm_ptr, len(B.big), bt, outa.ctypes.data, ctypes.byref(anyz))
                    if rc:
                        raise SystemExit(f"kimg_block failed ({rc}) on block {B.b}")
                    if not anyz.value:
                        return None
                    mask = np.any(outa != 0, axis=2)
                    live = np.nonzero(mask.any(axis=1))[0]
                    return (B, [int(i) for i in live], np.ascontiguousarray(np.transpose(outa[np.ix_(live, live)], (2, 0, 1))))

                with ThreadPoolExecutor(max_workers=max(1, int(arg("--threads", "8")))) as ex:
                    mats = [r_ for r_ in ex.map(one, blocks) if r_ is not None]
                kl.kimg_basis_free(hb)
            Bi = None
            if kl is None:
                Bi = np.empty((len(support), v), dtype=object)
                for j, vec_ in enumerate(vecs):
                    Bi[:, j] = vec_
            for B in (blocks if kl is None else []):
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
                # kfr2: DB = lcm of the records' denominators (the int64 ones by their distinct values), w = value * DB
                dm = B.den[m]
                DB = 1
                for q in np.unique(dm[dm > 0]).tolist():
                    DB = _lcm(DB, int(q))
                for t in m[dm == 0].tolist():
                    DB = _lcm(DB, B.big[int(B.num[t])].denominator)
                Img = np.zeros((B.n, B.n, v), dtype=object)
                for c0 in range(0, len(m), 20000):  # chunks: the products are big integers (memory, SU(3) L11 77 GB)
                    mc = m[c0:c0 + 20000]
                    dmc = B.den[mc]
                    u_, inv_ = np.unique(dmc, return_inverse=True)
                    fac = np.array([DB // int(x) if x > 0 else 0 for x in u_.tolist()], dtype=object)
                    w = B.num[mc].astype(object) * fac[inv_]  # = value * DB exactly (den divides DB)
                    for j_ in np.nonzero(dmc == 0)[0].tolist():
                        w[j_] = int(B.big[int(B.num[mc[j_]])] * DB)
                    contrib = w[:, None] * Bi[colmap[B.key[mc]]]
                    np.add.at(Img, (B.lo[mc], B.hi[mc]), contrib)
                    off = B.lo[mc] != B.hi[mc]
                    np.add.at(Img, (B.hi[mc][off], B.lo[mc][off]), contrib[off])
                    del contrib, w
                live = np.nonzero(mask.any(axis=1))[0]
                Mf = np.zeros((v, len(live), len(live)))
                # kfr2 v2: vectorized over the entries; x / D (Python int true division) is correctly rounded, as
                # ffloat(Fraction(x, D)) of kfr.py
                sub = Img[np.ix_(live, live)]
                msk = mask[np.ix_(live, live)]
                for t in range(v):
                    Dt = DB * S_t[t]
                    vals = np.frompyfunc(lambda x_, D_=Dt: _qdiv(x_, D_), 1, 1)(sub[:, :, t]).astype(np.float64)
                    vals[~msk] = 0.0
                    Mf[t] = vals
                del Img, sub
                mats.append((B, [int(i) for i in live], Mf))
            tk = tick("probe: exact images", tk)
            if not mats:
                return None, f"{v}-dim, support {len(support)}, no block"
            probe_no[0] += 1
            d = run_probe(G, basis, mats, out, sdpa, probe_no[0], note, ub=(support, vecs, S_t))
            tk = tick("probe: run_probe (SDPA, face, rounding, exact check)", tk)
            if d is None:
                seen_none.add(sig)
            return d, f"{v}-dim (exact basis), support {len(support)}, {len(mats)} blocks"
        # ---- large support, v19 (--khp): the basis to a number of bits and one exact vector (hp_route)
        if khp_lib() is not None and Zc is not None and hasattr(kimg_lib(), "kimg_pmask"):
            return hp_route()
        # ---- large support: the decision on a numerical orthonormal basis (the engine's general probe does the same)
        nmax = int(arg("--num-max-vars", "0"))
        if nmax and v > nmax:  # v11: the numerical probe's SDP (v variables over every block) not attempted beyond nmax
            UNDECIDED[G] = f"{v}-dim on {len(support)} keys: not probed (--num-max-vars {nmax})"
            return None, f"{v}-dim, support {len(support)} > --exact-support {exact_max}: numerical probe skipped (--num-max-vars {nmax})"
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
        kl = kimg_lib()
        if kl is not None:
            # v3: the float images and the mod-p mask in C (libkimg kimg_fblock: record order, product then sum, as
            # numpy's), blocks in threads; kfr.py's temporaries were records x v doubles, several times
            from concurrent.futures import ThreadPoolExecutor
            Bn_c, Vk_c = np.ascontiguousarray(Bn, dtype=np.float64), np.ascontiguousarray(Vk, dtype=np.int64)

            def onef(B):
                if B.n == 0 or not len(B.lo):
                    return None
                m_ = len(B.lo)
                if kl.kimg_count(m_, B.key.ctypes.data, colmap.ctypes.data) == 0:
                    return None
                vf_ = B.vf
                Fb = np.zeros((B.n, B.n, v))
                mk = np.zeros((B.n, B.n), dtype=np.uint8)
                rc = kl.kimg_fblock(B.n, v, m_, B.lo.ctypes.data, B.hi.ctypes.data, B.key.ctypes.data, vf_.ctypes.data,
                                    B.vp.ctypes.data, colmap.ctypes.data, Bn_c.ctypes.data, Vk_c.ctypes.data, P,
                                    Fb.ctypes.data, mk.ctypes.data)
                B._vf = None
                if rc:
                    raise SystemExit(f"kimg_fblock failed ({rc}) on block {B.b}")
                mask = mk.astype(bool)
                if not mask.any():
                    return None
                live = np.nonzero(mask.any(axis=1))[0]
                return np.transpose(Fb[np.ix_(live, live)], (2, 0, 1))

            with ThreadPoolExecutor(max_workers=max(1, int(arg("--threads", "8")))) as ex:
                mats_f = [r_ for r_ in ex.map(onef, blocks) if r_ is not None]
        for B in (blocks if kl is None else []):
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
        tk = tick("probe: numerical basis and images", tk)
        if not mats_f:
            return None, f"{v}-dim (numerical), no block"
        probe_no[0] += 1
        phase, value, x = sdpa_probe(mats_f, os.path.join(out, f"probe{probe_no[0]}_num.dat-s"), sdpa)
        tk = tick("probe: numerical SDPA", tk)
        note(f"  probe {probe_no[0]} (numerical basis): {v} variables, support {len(support)}, {len(mats_f)} blocks, "
             f"singular values around the null space {gap[0]:.2e} | {gap[1]:.2e}; {phase}, value {value:.6e}")
        if value is None or value < 1e-3:
            seen_none.add(sig)
            # v19: said plainly. A float64 basis of this null space decides little (SU(3) L12, 2g >= 12: the singular
            # values on both sides of the null space were 9.65e-15, and the "none" was reported as a result)
            UNDECIDED[G] = (f"{v}-dim on {len(support)} keys: decided on a float64 basis (singular values around the null "
                            f"space {gap[0]:.2e} | {gap[1]:.2e}, value {value}); needs --khp")
            return None, f"{v}-dim, support {len(support)}, {len(mats_f)} blocks, numerical value {value} (float64 basis: NOT reliable)"
        note(f"  probe {probe_no[0]}: a direction on the numerical basis with support {len(support)} > --exact-support "
             f"{exact_max}: not extracted (raise --exact-support)")
        return None, "numerical direction not extracted"

    last_save = [0.0]

    def save_state(tag):
        # v4: --save-every SECONDS (default 0: every call): at SU(3) L12 a state is ~110 GB; the final one is always written
        every = float(arg("--save-every", "0"))
        if tag != "final" and every > 0 and time.time() - last_save[0] < every:
            note(f"  state not saved ({tag}): the last one is {time.time() - last_save[0]:.0f} s old")
            return
        last_save[0] = time.time()
        # kfr2 (format 2): the blocks' compact arrays; E_rows (dicts of Fractions, ~1e8 entries at SU(3) L12) written
        # once to kfr_erows.pkl, the state keeps their count and the file's name
        ef = os.path.join(out, "kfr_erows.pkl")
        if not os.path.exists(ef):
            with open(ef + ".tmp", "wb") as w:
                pickle.dump(E_rows, w, protocol=pickle.HIGHEST_PROTOCOL)
            os.replace(ef + ".tmp", ef)
        tmp = os.path.join(out, "kfr_state.pkl.tmp")
        with open(tmp, "wb") as w:
            pickle.dump({"format": 2, "K": K, "unit": unit, "E_rows_n": len(E_rows), "E_rows_file": ef, "cuts": list(cuts),
                         "cx": cx, "cy": cy, "obs_x": obs_x, "obs_y": obs_y, "stats": dict(stats), "tag": tag,
                         "free_keys": list(free_keys), "blocks": [B.state() for B in blocks if B.n]}, w,
                        protocol=pickle.HIGHEST_PROTOCOL)
        os.replace(tmp, os.path.join(out, "kfr_state.pkl"))
        tick("save_state", last_save[0])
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
    grades = sorted(set(int(g) for g in growth if g >= 0), reverse=True)
    if arg("--grades", None):
        grades = [int(g) for g in arg("--grades", None).split(",")]
    gi = 0
    while gi < len(grades):
        G = grades[gi]
        allowed = growth >= G
        t = time.time()
        tim0 = dict(TIM)
        d, why = probe(G, allowed)
        if "--timing" in sys.argv and time.time() - t > 60:
            log("  phases of this probe: " + "; ".join(f"{k_} {v_ - tim0.get(k_, 0.0):.0f} s" for k_, v_ in TIM.items()
                                                       if v_ - tim0.get(k_, 0.0) >= 1.0))
        if d is None:
            note(f"probe 2g >= {G}: none ({why}, {time.time() - t:.1f} s)")
            gi += 1
            continue
        rows = 0
        changed = []
        tk = time.time()
        dflag = np.zeros(K, dtype=np.uint8)
        dflag[np.fromiter(d.keys(), dtype=np.int64)] = 1
        dh_main = None
        dctx_m = LASTDIR[1] if (LASTDIR and LASTDIR[0] is d) else None
        mod_done = set()
        if dctx_m is not None:
            # v18: the kernels of the images on the modular route (block_kernel), blocks in threads; the projection as before
            from concurrent.futures import ThreadPoolExecutor
            cand_ = [B for B in blocks if B.n and kimg_lib().kimg_any(len(B.lo), B.key.ctypes.data, dflag.ctypes.data)]

            def kern_(B):
                info = dctx_m.cache.get(B.b)
                if info is None:
                    info = block_shape(B, dctx_m)
                if info["zero"]:
                    return ("zero", None, None)
                if info.get("bad"):
                    return ("exact", None, None)
                vecs_ = block_kernel(B, dctx_m, info)
                if vecs_ is None:
                    return ("exact", None, None)
                return ("ok", info["S"], vecs_)

            with ThreadPoolExecutor(max_workers=max(1, int(arg("--threads", "8")))) as ex:
                res_ = list(ex.map(kern_, cand_))
            for B, (st_, S, vecs) in zip(cand_, res_):
                if st_ == "zero":
                    mod_done.add(B.b)
                    continue
                if st_ == "exact":
                    fallback_note(f"kernel of block {B.b}'s image not settled modulo primes: the exact image and echelon form")
                    continue  # the exact loop below takes it
                mod_done.add(B.b)
                if len(vecs) > 0:
                    Lm = flint.fmpz_mat(len(vecs), len(S), [x for vec_ in vecs for x in vec_]).lll()
                    vecs = [[int(Lm[i, j]) for j in range(len(S))] for i in range(len(vecs))]
                rows += len(S) - len(vecs)
                B.project(S, vecs)
                changed.append(B)
            dctx_m.free()
            LASTDIR[:] = []
        for B in blocks:
            if B.n == 0 or B.b in mod_done:
                continue
            if kimg_lib() is not None and not kimg_lib().kimg_any(len(B.lo), B.key.ctypes.data, dflag.ctypes.data):
                continue  # no record of d's keys: the image is zero
            if dh_main is None:
                dh_main = d_handle(d)
            M = B.exact_at(d, dh_main)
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
            MSi = [[int(v * Mi_den) for v in row] for row in MS]
            vecs = None
            mbits_ = max((abs(x).bit_length() for row in MSi for x in row), default=1)
            if ("--psd-arb" in sys.argv and len(S) >= 2) or (len(S) >= 6 and mbits_ * len(S) >= 20000):
                # v17: the kernel modulo p and by one exact solve (the rational echelon form of a block with entries
                # of thousands of bits grows to len(S) times that)
                vecs = nullspace_sparse([{j: x for j, x in enumerate(row) if x} for row in MSi], len(S), note)
                if vecs is None:
                    fallback_note(f"kernel of a {len(S)} x {len(S)} image with {mbits_}-bit entries by the rational echelon form")
            if vecs is None:
                Mi = flint.fmpz_mat(len(S), len(S), [x for row in MSi for x in row])
                vecs = nullspace_q(Mi)  # the kernel of the S x S part (primitive integer vectors over S)
            if len(vecs) > 0:
                # LLL: short integer vectors, so the projected entries stay small (large combinations cancel and
                # amplify the numerical map's error in kexport: SU(3) L10 entries of 10^18 moved x2 min by 2%)
                Lm = flint.fmpz_mat(len(vecs), len(S), [x for vec_ in vecs for x in vec_]).lll()
                vecs = [[int(Lm[i, j]) for j in range(len(S))] for i in range(len(vecs))]
            rows += len(S) - len(vecs)
            B.project(S, vecs)
            changed.append(B)
        d_free(dh_main)
        tk = tick("direction: exact_at, kernels of the images, LLL, project", tk)
        stats["recession"] += 1
        stats["recession_rows"] += rows
        seen_none.clear()
        UNDECIDED.clear()
        note(f"probe 2g >= {G}: direction accepted ({why}), {len(d)} keys, {rows} rows projected ({time.time() - t:.1f} s)")
        tk = time.time()
        k1 = kernels(changed)  # cuts leave the blocks' images unchanged: only projected blocks can gain kernels
        tk = tick("direction: kernels", tk)
        l1 = lineality()
        tk = tick("direction: lineality", tk)
        stats["kernel_rows"] += k1
        stats["lineality"] += l1
        note(f"  then: {k1} kernel rows, {l1} lineality; free directions {N.shape[1]}; "
             f"totals {stats}")
        save_state(f"after direction {stats['recession']}")
        gi = 0  # restart from the top grade
    note(f"done: {stats}; {N.shape[1]} free directions, {sum(1 for B in blocks if B.n)} blocks, "
         f"{sum(B.n for B in blocks)} rows")
    for g_u in sorted(UNDECIDED, reverse=True):
        note(f"NOT DECIDED, 2g >= {g_u}: {UNDECIDED[g_u]}")
    if not UNDECIDED:
        note("every probe was decided (exact basis, or a basis to --hp-bits bits with an exact direction)")
    save_state("final")
    if "--timing" in sys.argv:
        log("timing: " + "; ".join(f"{k_} {v_:.1f} s" for k_, v_ in sorted(TIM.items(), key=lambda kv: -kv[1])))


def sdpa_probe(blocks_f, path, sdpa):
    """max sum_b tr B_b(x) s.t. B_b(x) = sum_t x_t F_bt >= 0 (each block row-scaled by its diagonal magnitudes),
    sum_b tr B_b(x) <= 1, by SDPA-DD: (phase, value, x). v6: the scaled blocks are made one at a time, twice (the
    traces, then the file), not kept beside the unscaled ones: the same numbers in the same order"""
    v = blocks_f[0].shape[0]

    def scaled(Mf):
        dmax = np.abs(np.einsum("tii->ti", Mf)).max(axis=0)
        dmax[dmax == 0] = 1.0
        Dg = 1.0 / np.sqrt(dmax)
        return Mf * Dg[None, :, None] * Dg[None, None, :]

    tau = np.zeros(v)
    for Mf0 in blocks_f:
        tau += np.einsum("tii->t", scaled(Mf0))
    with open(path, "w") as w:
        sizes = [Mf.shape[1] for Mf in blocks_f]
        w.write(f'"kfr probe"\n{v}\n{len(sizes) + 1}\n{" ".join(map(str, sizes))} -1\n')
        w.write(" ".join(f"{-float(x):.17g}" for x in tau) + "\n")
        for bi, Mf0 in enumerate(blocks_f, start=1):
            Mf = scaled(Mf0)
            n = Mf.shape[1]
            iu = np.triu_indices(n)
            for t in range(v):
                vals = Mf[t][iu]
                nz = np.nonzero(vals)[0]
                w.write("".join(f"{t + 1} {bi} {iu[0][q] + 1} {iu[1][q] + 1} {float(vals[q]):.17g}\n" for q in nz))
            del Mf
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
    tk = time.time()
    subprocess.run([sdpa, "-ds", path, "-o", res, "-p", prm], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    tick("sdpa (inside the probes)", tk)
    try:
        txt = open(res).read()
        xs = txt.split("xVec =")[1].split("}")[0].replace("{", "").replace("\n", "").split(",")
        x = np.array([float(q) for q in xs if q.strip()])
        obj = float(txt.split("objValPrimal =")[1].split()[0])
        phase = txt.split("phase.value =")[1].split()[0]
        return phase, -obj, x
    except Exception:
        return "unreadable", None, None


def exact_rows(B, live, i, basis, keys=None, rr=None):
    """row live[i] of block B over the basis (exact): one list per basis vector, over the live columns. keys (v3): the
    sorted keys of the basis vectors; the row's other records add nothing and are not visited. rr (v6): those records,
    found by the caller's scan of the block"""
    pos = {r: c for c, r in enumerate(live)}
    row = live[i]
    out = [[Fraction(0)] * len(live) for _ in basis]
    if rr is None:
        rr = B.row_records(row)
        if keys is not None:
            rr = rr[np.isin(B.key[rr], keys)]
    for t_, val in zip(rr.tolist(), B.exact(rr)):
        a, c, key = int(B.lo[t_]), int(B.hi[t_]), int(B.key[t_])
        other = c if a == row else a
        j = pos.get(other)
        if j is None:
            continue
        for t, bv in enumerate(basis):
            x = bv.get(key)
            if x:
                out[t][j] += val * x
    return out


def accept_direction(d, mats):
    """v19: run_probe's exact acceptance for a direction found by the large-support route: every block with an image
    on V is zero or positive semidefinite at d and one is nonzero. Above 4000-bit entries (or --mod-accept) the
    modular route of v18 (zero pattern and rank modulo primes, PSD certified in balls), else the exact images."""
    ok, nonzero = True, False
    dbits_ = max((abs(q.numerator).bit_length() for q in d.values()), default=0)
    use_mod = (bool(d) and kimg_lib() is not None and kflint_lib() is not None and hasattr(kflint_lib(), "kflint_pd")
               and hasattr(kimg_lib(), "kimg_modimg") and "--exact-accept" not in sys.argv
               and ("--mod-accept" in sys.argv or dbits_ >= 4000))
    dh = None
    if use_mod:
        from concurrent.futures import ThreadPoolExecutor
        dctx = DirCtx(d)
        with ThreadPoolExecutor(max_workers=max(1, int(arg("--threads", "8")))) as ex:
            infos = list(ex.map(lambda it: block_verdict(it[0], dctx), mats))
        for (B, live, Mf), info in zip(mats, infos):
            if info["zero"]:
                continue
            nonzero = True
            psd = info["psd"]
            if psd is None:
                fallback_note(f"PSD of block {B.b} at the direction undecided in balls: the exact image and elimination")
                if dh is None:
                    dh = d_handle(d)
                psd = exact_psd(B.exact_at(d, dh))
                info["psd"] = psd
            if not psd:
                ok = False
                break
        if ok and nonzero:
            LASTDIR[:] = [d, dctx]
        else:
            dctx.free()
    else:
        dh = d_handle(d)
        for B, live, Mf in mats:
            M = B.exact_at(d, dh)
            if not is_zero_mat(M):
                nonzero = True
                if not exact_psd(M):
                    ok = False
                    break
    d_free(dh)
    return ok and nonzero


def run_probe(G, basis, mats, out, sdpa, no, note, ub=None):
    """the probe SDP by SDPA-DD over the basis vectors (float matrices from exact images); the direction rounded in the
    optimal face's exact basis (zero rows' exact entries recomputed from the records) and checked exactly. ub (v12):
    the basis as integers, (support keys, integer vectors over them, their integer scales): the face's exact rows are
    then made in C (libkimg kimg_face), not by exact_rows"""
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
        conds_int = None  # v12: the conditions as integer rows (the C route)
        cface = ub is not None and kimg_lib() is not None
        if cface:
            import ctypes
            from math import gcd as _gcd
            kl = kimg_lib()
            sup_, U_, sig_ = ub
            ns_ = len(sup_)
            btxt = [f"{ns_} {v}"]
            for i in range(ns_):
                btxt += [hx(U_[t_][i]) for t_ in range(v)]
            btxt += [hx(x_) for x_ in sig_]
            hb = kl.kimg_basis(("\n".join(btxt) + "\n").encode())
            del btxt
            if not hb:
                raise SystemExit("kimg_basis failed (face)")
            cm_ = -np.ones(KTOT[0], dtype=np.int64)
            cm_[np.array(sup_, dtype=np.int64)] = np.arange(ns_)
            Lam = 1
            for x_ in sig_:
                Lam = _lcm(Lam, int(x_))
            scl = [Lam // int(x_) for x_ in sig_]
            conds_int = []
        bkeys = None if cface else np.array(sorted(set().union(*basis)), dtype=np.int64)
        for (B, live, Mf) in mats:
            dmax = np.abs(np.einsum("tii->ti", Mf)).max(axis=0)
            dmax[dmax == 0] = 1.0
            X = np.einsum("t,tij->ij", x, Mf) / np.sqrt(np.outer(dmax, dmax))
            dg = np.diag(X)
            top = max(dg.max(), 1e-300)
            zi = [i for i in range(len(live)) if dg[i] <= ZERO_DIAG * top]
            if cface:
                if zi:
                    rowflag = np.zeros(B.n, dtype=np.uint8)
                    rowflag[np.array([live[i] for i in zi], dtype=np.int64)] = 1
                    liveflag = np.zeros(B.n, dtype=np.uint8)
                    liveflag[np.array(live, dtype=np.int64)] = 1
                    bt = B.bigtext()
                    ptr = kl.kimg_face(hb, B.n, len(B.lo), B.lo.ctypes.data, B.hi.ctypes.data, B.key.ctypes.data,
                                       B.num.ctypes.data, B.den.ctypes.data, cm_.ctypes.data, len(B.big), bt,
                                       rowflag.ctypes.data, liveflag.ctypes.data)
                    if not ptr:
                        raise SystemExit(f"kimg_face failed on block {B.b}")
                    lines = ctypes.string_at(ptr).decode().split("\n")
                    kl.kimg_free(ptr)
                    for ln in lines[1:]:
                        if ln:
                            tok = ln.split(" ")
                            conds_int.append([int(tok[2 + t_], 16) * scl[t_] for t_ in range(v)])
                continue
            recs_of = None
            if zi and kimg_lib() is not None:
                bflag = np.zeros(KTOT[0], dtype=np.uint8)
                bflag[bkeys] = 1
                recs_of = rows_records(B, [live[i] for i in zi], bflag)
            for i in zi:
                if True:
                    rows_ = exact_rows(B, live, i, basis, bkeys, None if recs_of is None else recs_of[live[i]])
                    for j in range(len(live)):
                        r = [rows_[t][j] for t in range(v)]
                        if any(r):
                            conds.append(r)
        if cface:
            kl.kimg_basis_free(hb)
        if conds_int:
            A = flint.fmpz_mat(len(conds_int), v)
            for r, row in enumerate(conds_int):
                g_ = 0
                for q in row:
                    g_ = _gcd(g_, abs(q))
                for t, q in enumerate(row):
                    A[r, t] = q // g_
            vecs = nullspace_q(A)
            k = len(vecs)
            F = np.array([[vecs[j][t] for j in range(k)] for t in range(v)], dtype=object).reshape(v, k)
        elif conds:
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
        if cface:
            # v16: d = sum_t alpha_t U_t / sig_t in integers (FLINT), then its primitive integer multiple: a positive
            # scale of kfr.py's d, and only d's ray matters (the blocks' images are tested for PSD and their kernels
            # taken). kfr.py's Fraction sums are quadratic in the entries' length (1e5 bits at SU(3) L12).
            wq = [alpha[t] / int(sig_[t]) for t in range(v)]
            Lw = 1
            for q in wq:
                Lw = _lcm(Lw, q.denominator)
            cfz = [flint.fmpz(q.numerator * (Lw // q.denominator)) for q in wq]
            dz = [flint.fmpz(0)] * ns_
            for t in range(v):
                if cfz[t] != 0:
                    ct, Ut = cfz[t], U_[t]
                    for i in range(ns_):
                        if Ut[i]:
                            dz[i] = dz[i] + ct * flint.fmpz(Ut[i])
            gz = flint.fmpz(0)
            for x_ in dz:
                if x_ != 0:
                    gz = zgcd(gz, x_)
            if gz != 0:
                for i in range(ns_):
                    if dz[i] != 0:
                        d[sup_[i]] = Fraction(int(dz[i] // gz))
            note(f"  probe {no} round {rnd}: direction on {len(d)} keys, integer entries up to "
                 f"{max((abs(q.numerator).bit_length() for q in d.values()), default=0)} bits")
        else:
            for t in range(v):
                if alpha[t]:
                    for key, val in basis[t].items():
                        d[key] = d.get(key, Fraction(0)) + alpha[t] * val
        d = {k_: q for k_, q in d.items() if q}
        ok, nonzero = True, False
        dbits_ = max((abs(q.numerator).bit_length() for q in d.values()), default=0)
        use_mod = (cface and bool(d) and kflint_lib() is not None and hasattr(kflint_lib(), "kflint_pd")
                   and hasattr(kimg_lib(), "kimg_modimg") and "--exact-accept" not in sys.argv
                   and ("--mod-accept" in sys.argv or dbits_ >= 4000))
        dh = None
        if use_mod:
            # v18: the blocks at d modulo primes, PSD certified in balls (see block_verdict); d has dbits_-bit entries
            from concurrent.futures import ThreadPoolExecutor
            dctx = DirCtx(d)
            with ThreadPoolExecutor(max_workers=max(1, int(arg("--threads", "8")))) as ex:
                infos = list(ex.map(lambda it: block_verdict(it[0], dctx), mats))
            for (B, live, Mf), info in zip(mats, infos):
                if info["zero"]:
                    continue
                nonzero = True
                psd = info["psd"]
                if psd is None:
                    fallback_note(f"PSD of block {B.b} at the direction undecided in balls: the exact image and elimination")
                    if dh is None:
                        dh = d_handle(d)
                    psd = exact_psd(B.exact_at(d, dh))
                    info["psd"] = psd
                if not psd:
                    ok = False
                    break
            if ok and nonzero:
                LASTDIR[:] = [d, dctx]
            else:
                dctx.free()
        else:
            dh = d_handle(d)
            for B, live, Mf in mats:
                M = B.exact_at(d, dh)
                if not is_zero_mat(M):
                    nonzero = True
                    if not exact_psd(M):
                        ok = False
                        break
        d_free(dh)
        if ok and nonzero:
            return d
        note(f"  probe {no} round {rnd}: rounded direction not exactly PSD ({'not PSD' if not ok else 'zero'}); "
             f"probing inside the face ({k} dims)")
        if cface:  # the new basis in integers: vector j = sum_t F[t][j] (Lam / sig_t) U_t over the scale cmax_j Lam
            Uz = [[flint.fmpz(x_) for x_ in U_[t]] for t in range(v)]
            Un = []
            for j in range(k):
                cj = [flint.fmpz(int(F[t, j]) * scl[t]) for t in range(v)]
                Un.append([int(sum((cj[t] * Uz[t][i] for t in range(v)), flint.fmpz(0))) for i in range(ns_)])
            ub = (sup_, Un, [int(cmax[j]) * Lam for j in range(k)])
            basis = [None] * k
        else:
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
