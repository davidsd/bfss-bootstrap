#!/usr/bin/env python3
"""su2elim.py: the exact elimination step of the mqm_bootstrap engine done with SparseRREF.

The engine's step (src/steps/elimination/elimination_step.cpp) reduces the exact rows to reduced row echelon form
over Q in a fixed column order and writes the free keys and the solved map. This tool does the same through the
external program SparseRREF (https://github.com/munuxi/SparseRREF), without touching the engine:

  export   rows payload -> Matrix Market file, columns in the engine's column order, + the permutation
  import   SparseRREF's RREF (+ the permutation) -> elimination payload (sections free, solved, rows)
  verify   an elimination payload against the exact rows, in exact arithmetic (Freivalds + a few full rows)
  compare  two elimination payloads: free keys, solved maps (values as exact rationals)
  info     the sections of a payload
  corrupt  test helper: a copy of an elimination payload with one coefficient changed (verify must fail on it)

Only the Python 3 standard library is used (3.8 or later). See README.md.
"""
import argparse
import itertools
import math
import mmap
import multiprocessing
import os
import random
import re
import struct
import sys
import time

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)  # the solved map's numbers pass CPython's default limit of 4300 digits at high levels


def die(msg):
    sys.stderr.write("su2elim: " + msg + "\n")
    sys.exit(2)


def say(msg):
    sys.stdout.write(msg + "\n")
    sys.stdout.flush()


# ---------------------------------------------------------------------------------------------------------------------
# The payload container (src/plan/payload.cpp): a sequence of sections, each a u16 name length, the name, a u64 content
# length and the content, little-endian. The first section of a name is the one read (find_section).

def section_table(path):
    """[(name, content offset, content length)] of a payload file"""
    out = []
    size = os.path.getsize(path)
    with open(path, "rb") as f:
        at = 0
        while at < size:
            f.seek(at)
            head = f.read(2)
            if len(head) < 2:
                die(path + ": truncated payload")
            nl = struct.unpack("<H", head)[0]
            name = f.read(nl)
            lb = f.read(8)
            if len(name) < nl or len(lb) < 8:
                die(path + ": truncated payload")
            cl = struct.unpack("<Q", lb)[0]
            start = at + 2 + nl + 8
            if start + cl > size:
                die(path + ": truncated payload")
            out.append((name.decode("latin-1"), start, cl))
            at = start + cl
    return out


def locate(path, name, required=True):
    for n, start, length in section_table(path):
        if n == name:
            return start, length
    if required:
        die("%s: the payload has no section %s" % (path, name))
    return None


def read_section(path, name, required=True):
    loc = locate(path, name, required)
    if loc is None:
        return None
    with open(path, "rb") as f:
        f.seek(loc[0])
        return f.read(loc[1])


def section_lines(path, name):
    """The lines of a section after its header line, without the newline, empty lines skipped (as the engine reads
    them); streamed, the section is never held whole."""
    start, length = locate(path, name)
    with open(path, "rb", buffering=1 << 22) as f:
        f.seek(start)
        left = length
        first = True
        while left > 0:
            line = f.readline(left)
            if not line:
                break
            left -= len(line)
            if first:
                first = False
                continue
            if line.endswith(b"\n"):
                line = line[:-1]
            if line:
                yield line


def section_header(name, length):
    raw = name.encode("latin-1")
    return struct.pack("<H", len(raw)) + raw + struct.pack("<Q", length)


def table(content):
    """a 'quantity kind value' section as a dict quantity -> value"""
    out = {}
    for line in content.decode("latin-1").split("\n")[1:]:
        f = line.split("\t")
        if len(f) == 3:
            out[f[0]] = f[2]
    return out


def keys_total(rows_path):
    t = table(read_section(rows_path, "rows"))
    if "keys_total" not in t:
        die(rows_path + ": the rows section has no keys_total")
    return int(t["keys_total"])


# ---------------------------------------------------------------------------------------------------------------------
# The engine's column order (elimination_step.cpp, from "The column order" on), for its default options (no usage
# order, no numerical pivots): the keys read at rational points last, each group in ascending key order. The unit key
# (the sector with an empty label and one key) is found on the way; it only decides the "consistent" flag.

def _stoll(s):
    m = re.match(r"\s*[+-]?[0-9]+", s)
    if not m:
        die("coordinates: not an integer: " + repr(s[:40]))
    return int(m.group())


def _count(s):
    return 0 if s == "" else s.count(",") + 1


def column_order(coords, K):
    """coords: the text of the rows payload's coordinates section ('' when absent).
    Returns (order, is_point, unit): order[column] = key, is_point[key], unit key or -1."""
    is_point = bytearray(K)
    unit = -1
    if coords:
        lines = coords.split("\n")
        b = 1 if lines[0].startswith("label\tkeys\t") else 0  # a keys column (else every sector dual)
        offset = 0
        ok = True
        for line in lines[1:]:
            if not ok:
                break
            if line == "":
                continue
            fl = line.split("\t")
            if len(fl) < 5 + b:
                ok = False
                break
            dual = fl[1 + b] == "dual"
            nm, npnt = _count(fl[2 + b]), _count(fl[3 + b])
            if not b and not dual:
                ok = False
            nk = _stoll(fl[1]) if b else nm + npnt
            if fl[0] == "" and nk == 1:
                unit = offset
            if dual:
                for q in range(nm, nm + npnt):
                    if 0 <= offset + q < K:
                        is_point[offset + q] = 1
            offset += nk
        if not ok or offset != K:
            is_point = bytearray(K)
            unit = -1
    order = sorted(range(K), key=lambda k: (is_point[k], k))
    return order, is_point, unit


# ---------------------------------------------------------------------------------------------------------------------
# export

class _NotGrouped(Exception):
    pass


def _parse_value(v, line):
    """an exact value 'p' or 'p/q' as (numerator, denominator)"""
    if v.endswith(b"i"):
        die("the rows are over Q(i) (value %r): SparseRREF reduces over Q only, use the engine's own step"
            % v[:40].decode("latin-1"))
    try:
        if b"/" in v:
            n, d = v.split(b"/")
            n, d = int(n), int(d)
            if d <= 0:
                raise ValueError
            return n, d
        return int(v), 1
    except ValueError:
        die("malformed exact row " + repr(line[:80]))


def cmd_export(a):
    t0 = time.time()
    K = keys_total(a.rows)
    coords = read_section(a.rows, "coordinates", required=False)
    order, is_point, unit = column_order(coords.decode("latin-1") if coords else "", K)
    pos = [0] * K
    for c, k in enumerate(order):
        pos[k] = c
    st = {"nnz": 0, "dup": 0, "zero": 0, "scaled": 0, "bits": 0, "rows": 0}

    def emit(out, index, ent):
        # one row: scaled to integers by the lcm of its denominators (the echelon form does not see the scale),
        # entries in ascending column order, a position listed twice summed
        if any(e[2] != 1 for e in ent):
            l = 1
            for e in ent:
                l = l * e[2] // math.gcd(l, e[2])
            ent = [(c, n * (l // d), 1) for c, n, d in ent]
            st["scaled"] += 1
        ent.sort()
        merged = []
        for c, n, _ in ent:
            if merged and merged[-1][0] == c:
                merged[-1][1] += n
                st["dup"] += 1
            else:
                merged.append([c, n])
        parts = []
        for c, n in merged:
            if n == 0:
                st["zero"] += 1
                continue
            if n.bit_length() > st["bits"]:
                st["bits"] = n.bit_length()
            parts.append("%d %d %d\n" % (index, c + 1, n))
        out.write("".join(parts))
        st["nnz"] += len(parts)
        st["rows"] += 1

    def entries():
        for line in section_lines(a.rows, "exact"):
            f = line.split(b"\t")
            if len(f) != 3:
                die("malformed exact row " + repr(line[:80]))
            k = int(f[1])
            if not 0 <= k < K:
                die("a key outside the keys in " + repr(line[:80]))
            n, d = _parse_value(f[2], line)
            yield f[0], pos[k], n, d

    def grouped(out):
        # the rows as they come (one row's lines together, the normal case): nothing is held but the current row
        closed = set()
        cur_raw, cur, ent, index = None, None, [], 0
        for raw, c, n, d in entries():
            if raw != cur_raw:
                rid = int(raw)
                if rid != cur:
                    if cur is not None:
                        index += 1
                        emit(out, index, ent)
                        closed.add(cur)
                        ent = []
                    if rid in closed:
                        raise _NotGrouped()
                    cur = rid
                cur_raw = raw
            ent.append((c, n, d))
        if cur is not None:
            index += 1
            emit(out, index, ent)

    def ungrouped(out):
        # a row's lines scattered: every row held, written in ascending row id (the engine's row order)
        rows = {}
        for raw, c, n, d in entries():
            rows.setdefault(int(raw), []).append((c, n, d))
        for index, rid in enumerate(sorted(rows), 1):
            emit(out, index, rows[rid])

    body = a.mtx + ".body.tmp"
    try:
        with open(body, "w", buffering=1 << 22) as out:
            grouped(out)
    except _NotGrouped:
        say("export: the lines of a row are not together in the exact section: every row is held in memory")
        for key in st:
            st[key] = 0
        with open(body, "w", buffering=1 << 22) as out:
            ungrouped(out)
    R = st["rows"]
    with open(a.mtx + ".tmp", "wb") as out:
        head = "%%MatrixMarket matrix coordinate integer general\n"
        head += "% su2elim export: column c holds the key of line c of the permutation file; rows scaled to integers\n"
        head += "%d %d %d\n" % (R, K, st["nnz"])
        out.write(head.encode())
        with open(body, "rb") as b:
            while True:
                chunk = b.read(1 << 24)
                if not chunk:
                    break
                out.write(chunk)
    os.replace(a.mtx + ".tmp", a.mtx)
    os.remove(body)
    perm = a.perm if a.perm else a.mtx + ".perm"
    with open(perm + ".tmp", "w") as out:
        out.write("# su2elim permutation 1\n")
        out.write("# rows_payload\t%s\n" % os.path.abspath(a.rows))
        out.write("# keys\t%d\n# rows\t%d\n# nnz\t%d\n# unit\t%d\n# points\t%d\n" % (K, R, st["nnz"], unit, sum(is_point)))
        out.write("column\tkey\tpoint\n")
        out.write("".join("%d\t%d\t%d\n" % (c, k, is_point[k]) for c, k in enumerate(order)))
    os.replace(perm + ".tmp", perm)
    say("export: %d rows x %d keys, %d nonzeros (%.1f a row), largest entry %d bits; %d rows scaled to integers, "
        "%d repeated positions summed, %d zeros dropped" % (R, K, st["nnz"], st["nnz"] / max(R, 1), st["bits"],
                                                            st["scaled"], st["dup"], st["zero"]))
    say("export: %d point keys (last columns), unit key %d; identity order: %s" %
        (sum(is_point), unit, "yes" if order == list(range(K)) else "no"))
    say("export: wrote %s and %s, %.1f s" % (a.mtx, perm, time.time() - t0))
    return 0


def read_perm(path):
    """the permutation file -> (key_of[column], unit key)"""
    key_of, unit, K = [], -1, None
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("#"):
                f2 = line[1:].strip().split("\t")
                if f2[0] == "unit":
                    unit = int(f2[1])
                if f2[0] == "keys":
                    K = int(f2[1])
                continue
            if not line or line.startswith("column"):
                continue
            c, k = line.split("\t")[:2]
            if int(c) != len(key_of):
                die(path + ": the columns are not in order")
            key_of.append(int(k))
    if K is None or len(key_of) != K or sorted(key_of) != list(range(K)):
        die(path + ": not a permutation of the keys")
    return key_of, unit


# ---------------------------------------------------------------------------------------------------------------------
# import

def round_dyadic(n, d, bits):
    """The number with `bits` significant bits nearest to n/d (n != 0, d > 0; ties to even), as (m, s): the value is
    m / 2^s for s > 0 (m odd) and m * 2^-s otherwise. The relative error is at most 2^-bits."""
    neg = n < 0
    a = -n if neg else n
    s = bits - (a.bit_length() - d.bit_length())  # a 2^s / d lies in (2^(bits-1), 2^(bits+1))
    while True:
        den = d if s >= 0 else d << -s
        q, r = divmod(a << s if s >= 0 else a, den)
        if q.bit_length() <= bits:
            break
        s -= 1
    if 2 * r > den or (2 * r == den and (q & 1)):
        q += 1
    if s > 0:
        t = min((q & -q).bit_length() - 1, s)
        q >>= t
        s -= t
    return (-q if neg else q), s


def digits_to_bits(digits):
    return int(math.ceil(digits * math.log2(10)))


_IMP = {}  # the state of the import workers (inherited by fork)


def _import_batch(lines):
    """Whole rows of SparseRREF's output (lines 'row col value', 1-based) -> per row (row, pivot column, the row's
    solved lines), the non-pivot columns met and the largest numerator and denominator (as digit strings)."""
    key_of, bits, pivcol = _IMP["key_of"], _IMP["bits"], _IMP.get("pivcol")
    out, used = [], set()
    best_n, best_d = b"", b""
    entries = 0

    def close_raw(r, ent):
        # --repivot: the row's pivot column from SparseRREF's pivot list; the other entries as they are
        nonlocal entries
        pc = pivcol.get(r)
        if pc is None:
            raise ValueError("row %d has entries and is not in the pivot list" % r)
        ent.sort()
        items, last, lead = [], -1, False
        for c, v in ent:
            if c == last:
                raise ValueError("row %d: column %d is listed twice" % (r, c + 1))
            last = c
            if c == pc:
                if v != b"1":
                    raise ValueError("row %d: the entry in its pivot column %d is %s, not 1"
                                     % (r, c + 1, v[:40].decode("latin-1")))
                lead = True
            elif v.partition(b"/")[0].lstrip(b"-").strip(b"0") != b"":
                used.add(c)
                items.append((c, v))
        if not lead:
            raise ValueError("row %d has no entry in its pivot column %d" % (r, pc + 1))
        entries += len(items)
        out.append((r, pc, items))

    def close(r, ent):
        nonlocal best_n, best_d, entries
        if pivcol is not None:
            return close_raw(r, ent)
        ent.sort()
        pc, pv = ent[0]
        if pv != b"1":
            raise ValueError("row %d: the leading entry (column %d) is %s, not 1: not a reduced echelon form"
                             % (r, pc + 1, pv[:40].decode("latin-1")))
        pk = key_of[pc]
        items = []
        last = pc
        for c, v in ent[1:]:
            if c == last:
                raise ValueError("row %d: column %d is listed twice" % (r, c + 1))
            last = c
            num, _, den = v.partition(b"/")
            neg = num[:1] == b"-"
            mag = num[1:] if neg else num
            if mag.strip(b"0") == b"":
                continue  # an explicit zero
            used.add(c)
            if len(mag) > len(best_n) or (len(mag) == len(best_n) and mag > best_n):
                best_n = mag
            if len(den) > len(best_d) or (len(den) == len(best_d) and den > best_d):
                best_d = den
            if bits:
                m, s = round_dyadic(-int(num), int(den) if den else 1, bits)
                nv = b"%d/%d" % (m, 1 << s) if s > 0 else b"%d" % (m << -s)
            else:
                nv = v[1:] if neg else b"-" + v  # pivot key = - sum of (echelon entry) * free key
            items.append((key_of[c], nv))
        items.sort()
        entries += len(items)
        out.append((r, pc, b"".join(b"%d\t%d\t%s\n" % (pk, fk, nv) for fk, nv in items)))

    cur, ent = None, []
    for line in lines:
        f = line.split()
        if len(f) != 3:
            raise ValueError("malformed line " + repr(line[:80]))
        r = int(f[0])
        if r != cur:
            if cur is not None:
                close(cur, ent)
            cur, ent = r, []
        ent.append((int(f[1]) - 1, f[2]))
    if cur is not None:
        close(cur, ent)
    return out, used, best_n, best_d, entries, len(lines)


def _row_batches(f, hint):
    """lists of lines holding whole rows (a row's lines are together in SparseRREF's output)"""
    carry = []
    while True:
        lines = f.readlines(hint)
        if not lines:
            if carry:
                yield carry
            return
        lines = carry + lines
        last = lines[-1].split(None, 1)[0]
        i = len(lines) - 1
        while i > 0 and lines[i - 1].split(None, 1)[0] == last:
            i -= 1
        if i == 0:
            carry = lines
            continue
        carry = lines[i:]
        yield lines[:i]


def _is_prime(n):
    """deterministic Miller-Rabin for n < 3.3e24"""
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    if n < 2:
        return False
    for q in small:
        if n % q == 0:
            return n == q
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for b in small:
        x = pow(b, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _leftmost_free(K, f, fidx, rowent, p):
    """The free columns of the reduced echelon form with the leftmost pivots, from an echelon form with other pivots.
    The kernel of the rows is spanned by the columns of N' (K x f): row c of N' is a unit vector for a free column c
    of the given form and minus its row's entries for a pivot column. A column c is free in the leftmost form exactly
    when row c of N' is independent of the rows after it. Decided modulo the prime p, scanning from the last column
    (the answer is certified afterwards by the exact map); None when p divides a denominator."""
    basis, F = [], []
    for c in range(K - 1, -1, -1):
        if len(F) == f:
            break
        v = [0] * f
        if c in fidx:
            v[fidx[c]] = 1
        else:
            for col, val in rowent[c]:
                num, _, den = val.partition(b"/")
                d = int(den) % p if den else 1
                if d == 0:
                    return None
                v[fidx[col]] = -int(num) * pow(d, -1, p) % p
        for pi, b in basis:
            t = v[pi]
            if t:
                v = [(x - t * y) % p for x, y in zip(v, b)]
        pi = next((i for i, x in enumerate(v) if x), None)
        if pi is None:
            continue
        inv = pow(v[pi], -1, p)
        basis.append((pi, [x * inv % p for x in v]))
        F.append(c)
    return F


def _invert(M):
    """the inverse of a square matrix of Fractions (rows as dicts column -> value), by Gauss-Jordan; rows as dicts"""
    from fractions import Fraction
    f = len(M)
    A = [dict(row) for row in M]
    B = [{i: Fraction(1)} for i in range(f)]
    used = [False] * f
    row_of = [0] * f
    size = lambda x: x.numerator.bit_length() + x.denominator.bit_length()
    for k in range(f):
        cand = [i for i in range(f) if not used[i] and k in A[i]]
        if not cand:
            raise ZeroDivisionError("singular")
        i = min(cand, key=lambda i: (len(A[i]) + len(B[i]), size(A[i][k])))
        used[i], row_of[k] = True, i
        t = A[i][k]
        if t != 1:
            A[i] = {c: x / t for c, x in A[i].items()}
            B[i] = {c: x / t for c, x in B[i].items()}
        for j in range(f):
            if j == i or k not in A[j]:
                continue
            t = A[j].pop(k)
            for src, dst in ((A[i], A[j]), (B[i], B[j])):
                for c, x in src.items():
                    if src is A[i] and c == k:
                        continue
                    y = dst.get(c, 0) - t * x
                    if y:
                        dst[c] = y
                    else:
                        dst.pop(c, None)
    return [B[row_of[k]] for k in range(f)]


def _repivot_cols(span):
    """The solved lines of the columns lo..hi-1 that are pivots of the leftmost form: row c of N = N' Minv, with
    Minv = U / E (integers U, one denominator E)."""
    lo, hi = span
    key_of, bits = _IMP["key_of"], _IMP["bits"]
    fidx, rowent, U, E, Fcols, Fset = (_IMP[x] for x in ("fidx", "rowent", "U", "E", "Fcols", "Fset"))
    gcd = math.gcd
    out = []
    entries = late = nb = db = 0
    for c in range(lo, hi):
        if c in Fset:
            continue
        if c in fidx:                      # free in SparseRREF's form: its row of N' is a unit vector
            S, Q = U[fidx[c]], E
        else:
            ent = []
            Dl = 1
            for col, val in rowent[c]:
                num, _, den = val.partition(b"/")
                d = int(den) if den else 1
                ent.append((fidx[col], -int(num), d))
                if Dl % d:
                    Dl = Dl * d // gcd(Dl, d)
            S = {}
            for k, n, d in ent:
                m = n * (Dl // d)
                for j, u in U[k].items():
                    S[j] = S.get(j, 0) + m * u
            Q = Dl * E
        pk = key_of[c]
        items = []
        for j, sv in S.items():
            if not sv:
                continue
            g = gcd(sv, Q)
            n, d = sv // g, Q // g
            if Fcols[j] < c:
                late += 1                  # a free column before the pivot: the free columns are not the leftmost form's
            nb, db = max(nb, n.bit_length()), max(db, d.bit_length())
            if bits:
                m2, s2 = round_dyadic(n, d, bits)
                nv = b"%d/%d" % (m2, 1 << s2) if s2 > 0 else b"%d" % (m2 << -s2)
            else:
                nv = b"%d/%d" % (n, d) if d != 1 else b"%d" % n
            items.append((key_of[Fcols[j]], nv))
        items.sort()
        entries += len(items)
        out.append((pk, b"".join(b"%d\t%d\t%s\n" % (pk, fk, nv) for fk, nv in items)))
    return out, entries, late, nb, db


def _repivot(K, rowent, threads):
    """SparseRREF's reduced echelon form with its own pivots (rowent: pivot column -> its row's other entries) ->
    the solved lines of the form with the leftmost pivots (the engine's): (blocks, free columns, entries, bits)."""
    from fractions import Fraction
    t0 = time.time()
    fprime = [c for c in range(K) if c not in rowent]
    f = len(fprime)
    fidx = {c: i for i, c in enumerate(fprime)}
    p = (1 << 61) - 1
    for attempt in range(4):
        F = None
        while F is None:
            F = _leftmost_free(K, f, fidx, rowent, p)
            if F is None:
                p -= 2
                while not _is_prime(p):
                    p -= 2
        if len(F) != f:
            die("repivot: %d independent kernel rows found, %d expected" % (len(F), f))
        Fcols = sorted(F)
        t1 = time.time()
        # M = the rows of N' at the leftmost form's free columns; N = N' M^-1 is the kernel basis with the identity there
        M = []
        for c in Fcols:
            if c in fidx:
                M.append({fidx[c]: Fraction(1)})
            else:
                M.append({fidx[col]: -Fraction(val.decode()) for col, val in rowent[c]})
        Minv = _invert(M)
        E = 1
        for row in Minv:
            for x in row.values():
                E = E * x.denominator // math.gcd(E, x.denominator)
        U = [{j: int(x * E) for j, x in row.items()} for row in Minv]
        t2 = time.time()
        _IMP.update(fidx=fidx, rowent=rowent, U=U, E=E, Fcols=Fcols, Fset=set(Fcols))
        step = max(1, K // (8 * threads))
        spans = [(lo, min(K, lo + step)) for lo in range(0, K, step)]
        if threads > 1:
            with multiprocessing.get_context("fork").Pool(threads) as pool:
                results = pool.map(_repivot_cols, spans)
        else:
            results = [_repivot_cols(sp) for sp in spans]
        blocks, entries, late, nb, db = {}, 0, 0, 0, 0
        for out, ne, la, n1, d1 in results:
            blocks.update(out)
            entries += ne
            late += la
            nb, db = max(nb, n1), max(db, d1)
        moved = len(set(Fcols) - set(fprime))
        say("repivot: %d of the %d free columns differ from SparseRREF's; free columns found modulo %d (%.1f s), "
            "%d x %d inverse with a %d-bit common denominator (%.1f s), map (%.1f s)"
            % (moved, f, p, t1 - t0, f, f, E.bit_length(), t2 - t1, time.time() - t2))
        if late == 0:
            return blocks, Fcols, entries, nb, db
        say("repivot: %d coefficients on free columns before their pivot: the prime %d misjudged the free columns, "
            "next prime" % (late, p))
        p -= 2
        while not _is_prime(p):
            p -= 2
    die("repivot: no prime gave the leftmost pivots")


def cmd_import(a):
    t0 = time.time()
    key_of, unit = read_perm(a.perm)
    K = len(key_of)
    bits = digits_to_bits(a.digits) if a.digits else 0
    _IMP["key_of"], _IMP["bits"] = key_of, bits
    if a.repivot:
        if not a.pivots:
            die("--repivot needs SparseRREF's pivot list (--pivots)")
        pivcol = {}
        with open(a.pivots) as f:
            for line in f:
                if line.strip():
                    r, c = line.split(",")
                    pivcol[int(r)] = int(c) - 1
        if len(set(pivcol.values())) != len(pivcol):
            die(a.pivots + ": a pivot column is listed twice")
        _IMP["pivcol"] = pivcol
    rowent = {}           # --repivot: pivot column -> the other entries of its row
    blocks = {}           # pivot key -> its lines of the solved section
    pivot_cols = set()
    used = set()
    best_n, best_d = b"", b""
    entries, last_row, nlines = 0, 0, 0
    with open(a.rref, "rb", buffering=1 << 22) as f:
        head = f.readline()
        while head.startswith(b"%"):
            head = f.readline()
        dims = head.split()
        if len(dims) != 3:
            die(a.rref + ": no 'nrow ncol nnz' header")
        nrow, ncol, nnz = (int(x) for x in dims)
        if ncol != K:
            die("%s has %d columns, the permutation %d keys" % (a.rref, ncol, K))
        batches = _row_batches(f, 1 << 23)
        pool = multiprocessing.get_context("fork").Pool(a.threads) if a.threads > 1 else None
        try:
            while True:
                window = list(itertools.islice(batches, 4 * a.threads if pool else 1))
                if not window:
                    break
                for out, u, bn, bd, ne, nl in (pool.map(_import_batch, window) if pool else map(_import_batch, window)):
                    nlines += nl
                    for r, pc, block in out:
                        if r <= last_row:
                            die("%s: the rows are not in increasing order at row %d" % (a.rref, r))
                        last_row = r
                        if pc in pivot_cols:
                            die("%s: two rows lead in column %d: not a reduced echelon form" % (a.rref, pc + 1))
                        pivot_cols.add(pc)
                        if a.repivot:
                            rowent[pc] = block
                        else:
                            blocks[key_of[pc]] = block
                    used |= u
                    entries += ne
                    if len(bn) > len(best_n) or (len(bn) == len(best_n) and bn > best_n):
                        best_n = bn
                    if len(bd) > len(best_d) or (len(bd) == len(best_d) and bd > best_d):
                        best_d = bd
        except ValueError as e:
            die("%s: %s" % (a.rref, e))
        finally:
            if pool:
                pool.terminate()
    if last_row > nrow:
        die("%s: row %d beyond the %d rows of the header" % (a.rref, last_row, nrow))
    if nlines != nnz:
        die("%s: %d entries, the header says %d (a truncated file?)" % (a.rref, nlines, nnz))
    # every row leads with a 1 in its own column (checked above) and has no entry in another row's leading column:
    # with that the rows are THE reduced row echelon form of their span for this column order (leftmost pivots)
    if used & pivot_cols:
        die("%s: column %d is a leading column and has entries in other rows: not a reduced echelon form"
            % (a.rref, min(used & pivot_cols) + 1))
    if a.repivot:
        if set(pivcol.values()) != pivot_cols:
            die("%s lists %d pivots, %s has %d rows with entries" % (a.pivots, len(pivcol), a.rref, len(pivot_cols)))
        blocks, fcols, entries, nb, db = _repivot(K, rowent, a.threads)
        pivot_cols = set(range(K)) - set(fcols)
        rowent.clear()
    elif a.pivots:
        listed = set()
        with open(a.pivots) as f:
            for line in f:
                if line.strip():
                    listed.add(int(line.split(",")[1]) - 1)
        if listed != pivot_cols:
            die("%s lists other pivot columns than the leading columns of %s (was SparseRREF run with --method 1?)"
                % (a.pivots, a.rref))
    rank = len(pivot_cols)
    free = sorted(key_of[c] for c in range(K) if c not in pivot_cols)
    # the unit moment <1> is 1: rows that solve the unit key to zero are inconsistent
    inconsistent = unit >= 0 and unit in blocks and blocks[unit] == b""
    fk = "key\n" + "".join("%d\n" % k for k in free)
    gate = "quantity\tkind\tvalue\nrows_rank\texact\t%d\nfree_keys\texact\t%d\nconsistent\texact\t%s\n" % (
        rank, len(free), "0" if inconsistent else "1")
    solved_head = b"key\tfree\tcoefficient\n"
    solved_len = len(solved_head) + sum(len(b) for b in blocks.values())
    with open(a.out + ".tmp", "wb", buffering=1 << 22) as out:
        out.write(section_header("free", len(fk)) + fk.encode())
        out.write(section_header("solved", solved_len) + solved_head)
        for k in sorted(blocks):
            out.write(blocks[k])
        out.write(section_header("rows", len(gate)) + gate.encode())
    os.replace(a.out + ".tmp", a.out)
    if not a.repivot:
        nb = int(best_n).bit_length() if best_n else 0
        db = int(best_d).bit_length() if best_d else 1
    say("import: rank %d, %d free keys, %d keys, %d solved coefficients, consistent %s"
        % (rank, len(free), K, entries, "0" if inconsistent else "1"))
    say("import: largest numerator %d bits, largest denominator %d bits, before any rounding" % (nb, db))
    if bits:
        say("import: coefficients rounded to %d significant digits = %d significant bits (relative error at most "
            "2^-%d), written as integers over powers of two" % (a.digits, bits, bits))
    say("import: wrote %s (%d bytes), %.1f s" % (a.out, os.path.getsize(a.out), time.time() - t0))
    return 0


# ---------------------------------------------------------------------------------------------------------------------
# verify

def _add(cell, n, d):
    """cell = [numerator, denominator] += n / d, the denominator kept as the lcm of those met (no reduction)"""
    num, den = cell
    if den == d:
        cell[0] = num + n
        return
    q, r = divmod(den, d)
    if r == 0:
        cell[0] = num + n * q
        return
    g = math.gcd(den, d)
    dd = d // g
    cell[0] = num * dd + n * (den // g)
    cell[1] = den * dd


_VER = {}  # the state of the verify workers (inherited by fork)


def _verify_range(span):
    """The solved lines in a byte range: sum over the lines (key P, free F, c) of t[P] * c per test vector t and free
    key F, exactly."""
    lo, hi = span
    mm, is_free, dense, sparse, K = _VER["mm"], _VER["is_free"], _VER["dense"], _VER["sparse"], _VER["K"]
    pos = _VER["pos"]
    T = len(dense)
    acc, pivots = {}, set()
    bad = lines = early = 0
    find = mm.find
    at = lo
    while at < hi:
        e = find(b"\n", at, hi)
        if e < 0:
            e = hi
        line = mm[at:e]
        at = e + 1
        if not line:
            continue
        lines += 1
        f = line.split(b"\t")
        if len(f) != 3:
            bad += 1
            continue
        k, fr = int(f[0]), int(f[1])
        if not (0 <= k < K and 0 <= fr < K) or is_free[k] or not is_free[fr]:
            bad += 1  # a solved key that is free, or a combination over a key that is not
            continue
        pivots.add(k)
        if pos[fr] < pos[k]:
            early += 1  # a free key before the solved key in the column order
        todo = [(t, dense[t][k]) for t in range(T) if dense[t][k]]
        if k in sparse:
            todo += sparse[k]
        if not todo:
            continue
        num, _, den = f[2].partition(b"/")
        n, d = int(num), (int(den) if den else 1)
        for t, w in todo:
            cell = acc.get((t, fr))
            if cell is None:
                acc[(t, fr)] = [w * n, d]
            else:
                _add(cell, w * n, d)
    return acc, pivots, bad, lines, early


def _to_integers(vec):
    """a dict key -> (n, d) list of fractions summed -> dict key -> integer, all scaled by the lcm of the denominators"""
    cells = {}
    for k, n, d in vec:
        if k in cells:
            _add(cells[k], n, d)
        else:
            cells[k] = [n, d]
    l = 1
    for num, den in cells.values():
        l = l * den // math.gcd(l, den)
    return {k: num * (l // den) for k, (num, den) in cells.items() if num}


def cmd_verify(a):
    t0 = time.time()
    K = keys_total(a.rows)
    free = [int(x) for x in read_section(a.elim, "free").split(b"\n")[1:] if x]
    gate = table(read_section(a.elim, "rows"))
    ok = True
    if free != sorted(set(free)) or (free and not (0 <= free[0] and free[-1] < K)):
        say("verify: FAIL: the free keys are not ascending keys below %d" % K)
        return 1
    is_free = bytearray(K)
    for k in free:
        is_free[k] = 1
    seed = a.seed if a.seed is not None else int.from_bytes(os.urandom(8), "little")
    rng = random.Random(seed)
    T = a.trials
    # the random integer combinations of the rows (Freivalds): a[t] = sum over the rows of w[t][row] * row, weights
    # in [1, 2^30]. Integer values are summed in place; rational ones are kept apart and the vector scaled at the end.
    dense = [[0] * K for _ in range(T)]
    ratio = [[] for _ in range(T)]
    weights, row_ids = {}, []
    cur_raw, w = None, None
    nlines = 0
    for line in section_lines(a.rows, "exact"):
        f = line.split(b"\t")
        if len(f) != 3:
            die("malformed exact row " + repr(line[:80]))
        if f[0] != cur_raw:
            cur_raw = f[0]
            rid = int(cur_raw)
            w = weights.get(rid)
            if w is None:
                w = weights[rid] = tuple(rng.getrandbits(30) + 1 for _ in range(T))
                row_ids.append(rid)
        k = int(f[1])
        if not 0 <= k < K:
            die("a key outside the keys in " + repr(line[:80]))
        nlines += 1
        v = f[2]
        if b"/" in v or v.endswith(b"i"):
            n, d = _parse_value(v, line)
            for t in range(T):
                ratio[t].append((k, w[t] * n, d))
        else:
            n = int(v)
            for t in range(T):
                dense[t][k] += w[t] * n
    for t in range(T):
        if ratio[t]:
            cells = {}
            for k, n, d in ratio[t]:
                if k in cells:
                    _add(cells[k], n, d)
                else:
                    cells[k] = [n, d]
            l = 1
            for num, den in cells.values():
                l = l * den // math.gcd(l, den)
            if l != 1:
                dense[t] = [x * l for x in dense[t]]
            for k, (num, den) in cells.items():
                dense[t][k] += num * (l // den)
    R = len(row_ids)
    t1 = time.time()
    # a few full rows, each substituted on its own: the first, the last and random ones
    chosen = []
    if a.full_rows > 0 and R:
        ids = sorted(row_ids)
        n = min(R, a.full_rows)
        if n >= R:
            chosen = ids
        elif n == 1:
            chosen = [rng.choice(ids)]
        else:
            chosen = sorted({ids[0], ids[-1]} | set(rng.sample(ids[1:-1], n - 2)))
    full = {rid: [] for rid in chosen}
    if chosen:
        want = {str(rid).encode() for rid in chosen}
        for line in section_lines(a.rows, "exact"):
            raw = line.split(b"\t", 1)[0]
            if raw in want or (raw[:1] in b"0+-" and int(raw) in full):
                f = line.split(b"\t")
                n, d = _parse_value(f[2], line)
                full[int(raw)].append((int(f[1]), n, d))
    rowvec = [_to_integers(full[rid]) for rid in chosen]
    sparse = {}
    for j, vec in enumerate(rowvec):
        for k, c in vec.items():
            if not is_free[k]:
                sparse.setdefault(k, []).append((T + j, c))
    # the pass over the solved map, in byte ranges of whole lines, one worker each
    start, length = locate(a.elim, "solved")
    fd = os.open(a.elim, os.O_RDONLY)
    mm = mmap.mmap(fd, 0, access=mmap.ACCESS_READ)
    end = start + length
    body = mm.find(b"\n", start, end)
    body = end if body < 0 else body + 1
    pieces = max(1, min(8 * a.threads, (end - body) // (1 << 16) + 1))
    cuts = {body, end}
    for i in range(1, pieces):
        at = body + (end - body) * i // pieces
        e = mm.find(b"\n", at - 1, end)
        cuts.add(end if e < 0 else e + 1)
    cuts = sorted(cuts)
    spans = [(cuts[i], cuts[i + 1]) for i in range(len(cuts) - 1)]
    coords = read_section(a.rows, "coordinates", required=False)
    order, _, unit = column_order(coords.decode("latin-1") if coords else "", K)
    pos = [0] * K
    for c, k in enumerate(order):
        pos[k] = c
    _VER.update(mm=mm, is_free=is_free, dense=dense, sparse=sparse, K=K, pos=pos)
    total, pivots = {}, set()
    bad = solved_lines = early = 0
    if a.threads > 1 and len(spans) > 1:
        with multiprocessing.get_context("fork").Pool(a.threads) as pool:
            results = pool.imap_unordered(_verify_range, spans)
            results = list(results)
    else:
        results = [_verify_range(s) for s in spans]
    for acc, piv, b, nl, ea in results:
        pivots |= piv
        bad += b
        solved_lines += nl
        early += ea
        for key, (num, den) in acc.items():
            if key in total:
                _add(total[key], num, den)
            else:
                total[key] = [num, den]
    t2 = time.time()
    if bad:
        ok = False
        say("verify: FAIL: %d solved lines are malformed, solve a free key or use a key that is not free" % bad)
    # a[F] + sum over the pivots P of a[P] c[P][F] = 0 for every free key F and every test vector a
    def residuals(t, at_free):
        wrong = []
        for fk in free:
            cell = total.get((t, fk))
            lhs = at_free(fk)
            if (lhs != 0) if cell is None else (cell[0] + lhs * cell[1] != 0):
                wrong.append(fk)
        return wrong
    for t in range(T):
        wrong = residuals(t, lambda fk: dense[t][fk])
        if wrong:
            ok = False
            say("verify: FAIL: random combination %d of the rows does not vanish on %d free keys (first: %d)"
                % (t + 1, len(wrong), wrong[0]))
    failed_rows = 0
    for j, rid in enumerate(chosen):
        wrong = residuals(T + j, lambda fk: rowvec[j].get(fk, 0))
        if wrong:
            ok = False
            failed_rows += 1
            say("verify: FAIL: row %d does not vanish on %d free keys (first: %d)" % (rid, len(wrong), wrong[0]))
    # the table, and the rank against the rows payload's own
    rank = K - len(free)
    notes = []
    if gate.get("rows_rank") != str(rank) or gate.get("free_keys") != str(len(free)):
        ok = False
        say("verify: FAIL: the rows table (rank %s, free %s) does not match %d keys - %d free keys"
            % (gate.get("rows_rank"), gate.get("free_keys"), K, len(free)))
    their = table(read_section(a.rows, "rows")).get("rows_rank")
    if their is not None:
        if their == str(rank):
            notes.append("rank %d = the rows payload's rows_rank" % rank)
        else:
            ok = False
            say("verify: FAIL: rank %d, the rows payload says rows_rank %s (the map vanishes on the rows but is not "
                "their full solution, or the rows payload is another one)" % (rank, their))
    else:
        notes.append("the rows payload states no rank: that every free key is free is NOT checked")
    # the pivots: a map in which every solved key is a combination of free keys that come after it in the column
    # order is the reduced echelon form with the leftmost pivots (it is an echelon form with those leading columns,
    # and the reduced echelon form is unique), so its free keys are the engine's choice for that order
    if early == 0:
        notes.append("every solved key uses only free keys after it in the engine's default column order: these "
                     "are the leftmost pivots, the engine's free keys")
    elif a.any_order:
        notes.append("%d coefficients on free keys before their solved key in the default column order (another "
                     "pivot choice, accepted: --any-order)" % early)
    else:
        ok = False
        say("verify: FAIL: %d coefficients are on free keys before their solved key in the engine's default column "
            "order: not the engine's pivots (--any-order accepts another choice)" % early)
    inconsistent = unit >= 0 and not is_free[unit] and unit not in pivots
    if gate.get("consistent") != ("0" if inconsistent else "1"):
        ok = False
        say("verify: FAIL: consistent is %s in the table, the unit key %d says %s"
            % (gate.get("consistent"), unit, "0" if inconsistent else "1"))
    say("verify: %d rows (%d entries), %d keys, %d free keys, %d solved coefficients over %d pivot keys with terms"
        % (R, nlines, K, len(free), solved_lines, len(pivots)))
    say("verify: %d random combinations of all rows (weights in [1, 2^30], seed %d) and %d full rows (%s), each "
        "substituted exactly on all %d free keys; %s" % (T, seed, len(chosen), ",".join(str(r) for r in chosen),
                                                         len(free), "; ".join(notes)))
    say("verify: %s (%.1f s: rows %.1f, solved map %.1f on %d workers)"
        % ("PASS" if ok else "FAIL", time.time() - t0, t1 - t0, t2 - t1, a.threads))
    return 0 if ok else 1


# ---------------------------------------------------------------------------------------------------------------------
# compare, info, corrupt

def _same_bytes(pa, la, pb, lb):
    if la[1] != lb[1]:
        return False
    with open(pa, "rb") as fa, open(pb, "rb") as fb:
        fa.seek(la[0])
        fb.seek(lb[0])
        left = la[1]
        while left > 0:
            n = min(left, 1 << 24)
            if fa.read(n) != fb.read(n):
                return False
            left -= n
    return True


def _solved_map(path):
    out = {}
    for line in section_lines(path, "solved"):
        k, f, v = line.split(b"\t")
        if v.lstrip(b"-").split(b"/")[0].strip(b"0") == b"":
            continue  # an explicit zero is no entry
        out[(int(k), int(f))] = v
    return out


def _fraction(v):
    n, _, d = v.partition(b"/")
    return int(n), (int(d) if d else 1)


def cmd_compare(a):
    t0 = time.time()
    fa = [int(x) for x in read_section(a.a, "free").split(b"\n")[1:] if x]
    fb = [int(x) for x in read_section(a.b, "free").split(b"\n")[1:] if x]
    same_free = sorted(fa) == sorted(fb)
    say("compare: free keys: %d and %d, %s" % (len(fa), len(fb), "the same" if same_free else "DIFFERENT"))
    ta, tb = table(read_section(a.a, "rows")), table(read_section(a.b, "rows"))
    say("compare: rows table: %s%s" % ("the same " if ta == tb else "DIFFERENT ", ta if ta == tb else (ta, tb)))
    la, lb = locate(a.a, "solved"), locate(a.b, "solved")
    ident = _same_bytes(a.a, la, a.b, lb)
    whole = _same_bytes(a.a, (0, os.path.getsize(a.a)), a.b, (0, os.path.getsize(a.b)))
    say("compare: solved sections byte-identical: %s; files byte-identical: %s" % ("yes" if ident else "no",
                                                                                   "yes" if whole else "no"))
    equal = ident
    worst = 0.0
    if not ident:
        A, B = _solved_map(a.a), _solved_map(a.b)
        only_a, only_b = len(A.keys() - B.keys()), len(B.keys() - A.keys())
        differ = textual = 0
        for key, va in A.items():
            vb = B.get(key)
            if vb is None or va == vb:
                continue
            textual += 1
            (na, da), (nb, db) = _fraction(va), _fraction(vb)
            if na * db != nb * da:
                differ += 1
                rel = abs(na * db - nb * da) / abs(nb * da)  # exact integers, correctly rounded quotient
                worst = max(worst, rel)
        say("compare: solved entries %d and %d: %d only in the first, %d only in the second, %d with different "
            "values as exact rationals (%d written differently)" % (len(A), len(B), only_a, only_b, differ, textual))
        if differ:
            say("compare: largest relative difference %s" % ("%.3e" % worst if worst > 0 else "below 1e-300"))
        equal = only_a == 0 and only_b == 0 and (differ == 0 or (a.tol is not None and worst <= a.tol))
    else:
        say("compare: solved maps equal (same bytes)")
    ok = same_free and equal and (a.tol is not None or ta == tb)
    if a.tol is not None:
        say("compare: %s within relative tolerance %.3e (%.1f s)" % ("EQUAL" if ok else "NOT EQUAL", a.tol, time.time() - t0))
    else:
        say("compare: %s as sets of (key, free, exact value) (%.1f s)" % ("EQUAL" if ok else "NOT EQUAL", time.time() - t0))
    return 0 if ok else 1


def cmd_info(a):
    for name, start, length in section_table(a.payload):
        with open(a.payload, "rb") as f:
            f.seek(start)
            head = f.read(min(length, 400)).decode("latin-1").split("\n")
        say("section %-12s %12d bytes   %s" % (name, length, " | ".join(x[:60].replace("\t", " ") for x in head[:3])))
    return 0


def cmd_corrupt(a):
    parts = []
    done = False
    for name, start, length in section_table(a.payload):
        with open(a.payload, "rb") as f:
            f.seek(start)
            content = f.read(length)
        if name == "solved" and not done:
            lines = content.split(b"\n")
            if a.line == 0:
                a.line = max(1, (len(lines) - 1) // 2)  # the middle line
            if not 1 <= a.line < len(lines) or not lines[a.line]:
                die("no solved line %d" % a.line)
            k, fr, v = lines[a.line].split(b"\t")
            num, _, den = v.partition(b"/")
            new = b"%d" % (int(num) + 1 if int(num) != -1 else 1)  # never zero
            lines[a.line] = k + b"\t" + fr + b"\t" + new + (b"/" + den if den else b"")
            say("corrupt: solved line %d: key %s free %s numerator + 1 (or -1 -> 1)" % (a.line, k.decode(), fr.decode()))
            content = b"\n".join(lines)
            done = True
        parts.append(section_header(name, len(content)) + content)
    with open(a.out, "wb") as f:
        f.write(b"".join(parts))
    return 0


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd")
    q = sub.add_parser("export", help="rows payload -> Matrix Market file + permutation")
    q.add_argument("rows", help="the rows payload (sections rows, exact, coordinates)")
    q.add_argument("mtx", help="the Matrix Market file to write")
    q.add_argument("--perm", help="the permutation file to write (default: MTX.perm)")
    q.set_defaults(run=cmd_export)
    q = sub.add_parser("import", help="SparseRREF output + permutation -> elimination payload")
    q.add_argument("rref", help="SparseRREF's output (-o) for the exported matrix")
    q.add_argument("perm", help="the permutation file of the export")
    q.add_argument("out", help="the elimination payload to write")
    q.add_argument("--digits", type=int, default=0, metavar="D",
                   help="round every coefficient to D significant decimal digits, written as an exact rational with "
                        "a power-of-two denominator (default: exact)")
    q.add_argument("--pivots", help="SparseRREF's pivot list (-o file + .piv, from --output-pivots), cross-checked")
    q.add_argument("--repivot", action="store_true",
                   help="the output of SparseRREF with another pivot choice (--method 0 or 2; needs --pivots): the "
                        "map is converted exactly to the leftmost pivots, the engine's")
    q.add_argument("-t", "--threads", type=int, default=1, help="worker processes")
    q.set_defaults(run=cmd_import)
    q = sub.add_parser("verify", help="elimination payload against the exact rows")
    q.add_argument("rows", help="the rows payload")
    q.add_argument("elim", help="the elimination payload")
    q.add_argument("--trials", type=int, default=2, help="random combinations of all rows (default 2)")
    q.add_argument("--full-rows", type=int, default=8, help="single rows substituted in full (default 8)")
    q.add_argument("--seed", type=int, help="seed of the weights and of the choice of rows (default: random)")
    q.add_argument("--any-order", action="store_true",
                   help="accept free keys that are not the leftmost-pivot choice of the engine's default column order")
    q.add_argument("-t", "--threads", type=int, default=1, help="worker processes")
    q.set_defaults(run=cmd_verify)
    q = sub.add_parser("compare", help="two elimination payloads")
    q.add_argument("a")
    q.add_argument("b")
    q.add_argument("--tol", type=float, help="accept relative differences up to this (for --digits payloads)")
    q.set_defaults(run=cmd_compare)
    q = sub.add_parser("info", help="the sections of a payload")
    q.add_argument("payload")
    q.set_defaults(run=cmd_info)
    q = sub.add_parser("corrupt", help="test helper: change one solved coefficient")
    q.add_argument("payload")
    q.add_argument("out")
    q.add_argument("--line", type=int, default=1, help="the solved line to change (1 = first, 0 = the middle one)")
    q.set_defaults(run=cmd_corrupt)
    a = p.parse_args()
    if not a.cmd:
        p.print_help()
        return 2
    if getattr(a, "threads", 1) < 1:
        die("--threads must be at least 1")
    return a.run(a)


if __name__ == "__main__":
    sys.exit(main())
