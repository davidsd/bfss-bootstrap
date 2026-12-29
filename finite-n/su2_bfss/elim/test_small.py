#!/usr/bin/env python3
"""test_small.py: a one-second logic test of su2elim.py on a made-up 10-key system.

A rows payload with point keys, rational values, a repeated position, a dependent row and scattered row lines is
exported; the Matrix Market file is reduced here with fractions and written the way SparseRREF writes its result
(or, with a second argument, reduced by the real SparseRREF binary); the import, verify, compare, corrupt and
--digits paths are run and checked against an elimination written directly from the engine's rules
(elimination_step.cpp) by separate code below.

usage: python3 test_small.py WORKDIR [SPARSERREF_BINARY]     (WORKDIR is created; its files are small and stay)
"""
import os
import subprocess
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import su2elim  # noqa: E402

TOOL = [sys.executable, os.path.join(HERE, "su2elim.py")]


def payload(sections):
    return b"".join(su2elim.section_header(n, len(c)) + c for n, c in sections)


def rref(rows, ncol):
    """leftmost-pivot reduced echelon form of a list of dicts column -> Fraction: [(pivot column, row dict)]"""
    rows = [dict(r) for r in rows]
    out = []
    for c in range(ncol):
        p = next((r for r in rows if r.get(c)), None)
        if p is None:
            continue
        rows.remove(p)
        s = p[c]
        p = {k: v / s for k, v in p.items()}
        new = []
        for group in (rows, [r for _, r in out]):
            for r in group:
                f = r.get(c)
                if f:
                    for k, v in p.items():
                        r[k] = r.get(k, 0) - f * v
                        if r[k] == 0:
                            del r[k]
        rows = [r for r in rows if r]
        out.append((c, p))
    return out


def run(*args, expect=0):
    r = subprocess.run(TOOL + list(args), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print("  $ su2elim.py " + " ".join(os.path.basename(x) if os.sep in x else x for x in args))
    print("    " + r.stdout.strip().replace("\n", "\n    "))
    assert r.returncode == expect, "exit %d, expected %d" % (r.returncode, expect)
    return r.stdout


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    work = sys.argv[1]
    binary = sys.argv[2] if len(sys.argv) > 2 else None
    os.makedirs(work, exist_ok=True)
    p = lambda name: os.path.join(work, name)
    # sectors: the unit (1 key); 2 probes + 1 point; a sector that is not dual (2 keys); 1 probe + 3 points
    coords = ("label\tkeys\tcoordinates\tprobes\tpoints\tpoint_seed\n"
              "\t1\tdual\t//\t\t1\n"
              "X:2\t3\tdual\t1.1//,2.2//\t7/3\t2\n"
              "Y:2\t2\tother\t3.3//,4.4//\t\t3\n"
              "Z:2\t4\tdual\t5.5//\t1/2,3/5,-2\t4\n")
    K = 10
    expect_points = [3, 7, 8, 9]                     # by construction of the sectors above
    expect_order = [0, 1, 2, 4, 5, 6, 3, 7, 8, 9]    # the keys that are not points, then the points
    rows = {
        3: {0: "2", 1: "-1/3", 3: "5", 9: "7/2"},
        5: {1: "4", 2: "1", 4: "-3/7", 7: "1"},
        8: {2: "6", 4: "1", 5: "2", 8: "-1/5", 9: "3"},
        11: {0: "1", 5: "-2", 6: "9", 3: "1/4"},
        12: {4: "5", 6: "-1", 7: "2/3", 8: "1"},
    }
    # a dependent row (row 3 + 2 row 5), written as a rational combination
    dep = {}
    for rid, w in ((3, 1), (5, 2)):
        for k, v in rows[rid].items():
            dep[k] = dep.get(k, 0) + w * Fraction(v)
    rows[20] = {k: str(v) for k, v in dep.items() if v}
    lines = []
    for rid in sorted(rows):
        for k, v in rows[rid].items():
            lines.append("%d\t%d\t%s" % (rid, k, v))
    lines.append("12\t6\t3")   # a repeated position (summed: key 6 of row 12 becomes 2) and scattered row lines
    rows[12][6] = "2"
    exact = "row\tkey\tvalue\n" + "\n".join(lines) + "\n"
    gate = "quantity\tkind\tvalue\nkeys_total\texact\t%d\nrows_rank\texact\t5\n" % K
    with open(p("rows.bin"), "wb") as f:
        f.write(payload([("field", b"key\tvalue\n"), ("exact", exact.encode()), ("coordinates", coords.encode()),
                         ("rows", gate.encode())]))

    print("export")
    out = run("export", p("rows.bin"), p("m.mtx"))
    assert "every row is held in memory" in out and "1 repeated positions summed" in out
    key_of, unit = su2elim.read_perm(p("m.mtx.perm"))
    assert key_of == expect_order and unit == 0, (key_of, unit)
    with open(p("m.mtx.perm")) as f:
        pts = [int(l.split("\t")[1]) for l in f if l[:1].isdigit() and l.rstrip().endswith("\t1")]
    assert sorted(pts) == expect_points, pts

    # the Matrix Market file reduced here and written the way SparseRREF writes a result over Q
    with open(p("m.mtx")) as f:
        body = [l.split() for l in f if not l.startswith("%")]
    nrow, ncol, nnz = (int(x) for x in body[0])
    assert (nrow, ncol, nnz) == (6, K, len(body) - 1)
    mat = [dict() for _ in range(nrow)]
    for r, c, v in body[1:]:
        assert "/" not in v
        mat[int(r) - 1][int(c) - 1] = Fraction(v)
    red = rref(mat, ncol)
    assert len(red) == 5
    if binary:
        print("SparseRREF (%s)" % binary)
        cmd = [binary, "-F", "QQ", "-t", "2", "--method", "1", "--output-pivots", "-o", p("m.rref"), p("m.mtx")]
        r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, stdin=subprocess.DEVNULL)
        print("    " + r.stdout.strip().replace("\n", "\n    "))
        assert r.returncode == 0 and "rank: 5 " in r.stdout, "SparseRREF failed"
    else:
        with open(p("m.rref"), "w") as f:
            f.write("%d %d %d\n" % (nrow, ncol, sum(len(r) for _, r in red)))
            for i, (c, r) in enumerate(reversed(red)):   # pivots in another order than the rows, a gap in the rows
                for col in sorted(r):
                    f.write("%d %d %s\n" % (i + (2 if i else 1), col + 1, r[col]))
        with open(p("m.rref.piv"), "w") as f:
            for i, (c, r) in enumerate(reversed(red)):
                f.write("%d, %d\n" % (i + (2 if i else 1), c + 1))

    # the expected payload, written directly from the engine's rules: columns = the keys that are not points then
    # the points; leftmost pivots; pivot key = - sum of (echelon entry) * free key; ascending keys
    pos = {k: c for c, k in enumerate(expect_order)}
    direct = rref([{pos[k]: Fraction(v) for k, v in rows[rid].items()} for rid in sorted(rows)], K)
    piv = {expect_order[c] for c, _ in direct}
    free = sorted(set(range(K)) - piv)
    solved = "key\tfree\tcoefficient\n"
    for pk, r in sorted((expect_order[c], r) for c, r in direct):
        for fk, v in sorted((expect_order[c], v) for c, v in r.items() if expect_order[c] != pk):
            solved += "%d\t%d\t%s\n" % (pk, fk, -v)
    fk = "key\n" + "".join("%d\n" % k for k in free)
    g2 = "quantity\tkind\tvalue\nrows_rank\texact\t%d\nfree_keys\texact\t%d\nconsistent\texact\t1\n" % (len(piv), len(free))
    with open(p("expected.bin"), "wb") as f:
        f.write(payload([("free", fk.encode()), ("solved", solved.encode()), ("rows", g2.encode())]))
    assert set(free) >= {7, 8, 9}, free   # the last point keys stay free

    print("import, exact")
    for threads in ("1", "3"):
        run("import", p("m.rref"), p("m.mtx.perm"), p("elim.bin"), "--pivots", p("m.rref.piv"), "-t", threads)
        with open(p("elim.bin"), "rb") as fa, open(p("expected.bin"), "rb") as fb:
            assert fa.read() == fb.read(), "the imported payload differs from the expected one"
    run("compare", p("elim.bin"), p("expected.bin"))
    print("verify")
    for threads in ("1", "4"):
        assert "PASS" in run("verify", p("rows.bin"), p("elim.bin"), "-t", threads)
    print("another pivot choice: the same relations solved for other keys")
    smap = {expect_order[c]: {expect_order[x]: -v for x, v in r.items() if x != c} for c, r in direct}
    pk = next(k for k in sorted(smap) if smap[k])          # this solved key and one of its free keys change roles
    fk0 = min(smap[pk])
    c0 = smap[pk].pop(fk0)
    swapped = {fk0: {pk: 1 / c0}}
    swapped[fk0].update({f: -v / c0 for f, v in smap.pop(pk).items()})
    for k, combo in smap.items():
        if fk0 in combo:
            w = combo.pop(fk0)
            for f, v in swapped[fk0].items():
                combo[f] = combo.get(f, 0) + w * v
        swapped[k] = {f: v for f, v in combo.items() if v}
    free2 = sorted(set(range(K)) - set(swapped))
    text = "key\tfree\tcoefficient\n" + "".join("%d\t%d\t%s\n" % (k, f, swapped[k][f])
                                                for k in sorted(swapped) for f in sorted(swapped[k]))
    with open(p("other.bin"), "wb") as f:
        f.write(payload([("free", ("key\n" + "".join("%d\n" % k for k in free2)).encode()), ("solved", text.encode()),
                         ("rows", g2.encode())]))
    assert "not the engine's pivots" in run("verify", p("rows.bin"), p("other.bin"), expect=1)
    assert "PASS" in run("verify", p("rows.bin"), p("other.bin"), "--any-order")
    run("compare", p("other.bin"), p("expected.bin"), expect=1)
    print("import --repivot: an echelon form with other pivots converted to the leftmost ones")
    with open(p("o.rref"), "w") as f, open(p("o.rref.piv"), "w") as g:   # the same map as SparseRREF would write it
        f.write("%d %d %d\n" % (nrow, ncol, sum(len(c) + 1 for c in swapped.values())))
        for i, k in enumerate(sorted(swapped, reverse=True), 1):
            ent = {pos[x]: -v for x, v in swapped[k].items()}
            ent[pos[k]] = Fraction(1)
            f.write("".join("%d %d %s\n" % (i, c + 1, ent[c]) for c in sorted(ent)))
            g.write("%d, %d\n" % (i, pos[k] + 1))
    for threads in ("1", "3"):
        assert "1 of the 5 free columns differ" in run("import", p("o.rref"), p("m.mtx.perm"), p("elim_rp.bin"),
                                                       "--pivots", p("o.rref.piv"), "--repivot", "-t", threads)
        with open(p("elim_rp.bin"), "rb") as fa, open(p("expected.bin"), "rb") as fb:
            assert fa.read() == fb.read(), "the re-pivoted payload differs from the expected one"
    run("import", p("o.rref"), p("m.mtx.perm"), p("x.bin"), "--pivots", p("o.rref.piv"), expect=2)   # without --repivot
    if binary:
        for method in ("0", "2"):
            cmd = [binary, "-F", "QQ", "-t", "2", "--method", method, "--output-pivots", "-o", p("m%s.rref" % method), p("m.mtx")]
            r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, stdin=subprocess.DEVNULL)
            assert r.returncode == 0 and "rank: 5 " in r.stdout, "SparseRREF --method %s failed" % method
            run("import", p("m%s.rref" % method), p("m.mtx.perm"), p("elim_m%s.bin" % method), "--pivots",
                p("m%s.rref.piv" % method), "--repivot")
            with open(p("elim_m%s.bin" % method), "rb") as fa, open(p("expected.bin"), "rb") as fb:
                assert fa.read() == fb.read(), "the re-pivoted payload of method %s differs from the expected one" % method
    print("negative controls")
    nlines = solved.count("\n") - 1
    for line in (1, nlines):
        run("corrupt", p("elim.bin"), p("bad.bin"), "--line", str(line))
        assert "FAIL" in run("verify", p("rows.bin"), p("bad.bin"), expect=1)
        run("compare", p("elim.bin"), p("bad.bin"), expect=1)
    # a row whose leading entry is not 1, and a pivot column with an entry in another row: both refused
    with open(p("m.rref")) as f:
        good = f.read().split("\n")
    with open(p("bad1.rref"), "w") as f:
        f.write("\n".join([good[0], good[1].rsplit(" ", 1)[0] + " 2"] + good[2:]))
    assert "not 1" in run("import", p("bad1.rref"), p("m.mtx.perm"), p("x.bin"), expect=2)
    lead = {}                               # row -> its leading column
    for l in good[1:]:
        if l:
            r, c = (int(x) for x in l.split()[:2])
            lead[r] = min(c, lead.get(r, c))
    ra = min(lead, key=lead.get)            # the row that leads first gets an entry in the last leading column
    cb = max(lead.values())
    nr, nc, nz = good[0].split()
    at = max(i for i, l in enumerate(good) if l and i and int(l.split()[0]) == ra)
    with open(p("bad2.rref"), "w") as f:
        f.write("\n".join(["%s %s %d" % (nr, nc, int(nz) + 1)] + good[1:at + 1] + ["%d %d 5" % (ra, cb)] + good[at + 1:]))
    assert "entries in other rows" in run("import", p("bad2.rref"), p("m.mtx.perm"), p("x.bin"), expect=2)
    with open(p("bad3.rref"), "w") as f:   # a truncated file
        f.write("\n".join(good[:-3] + [""]))
    assert "truncated" in run("import", p("bad3.rref"), p("m.mtx.perm"), p("x.bin"), expect=2)

    print("import --digits")
    run("import", p("m.rref"), p("m.mtx.perm"), p("elim_d.bin"), "--digits", "12")
    for line in su2elim.section_lines(p("elim_d.bin"), "solved"):
        v = line.split(b"\t")[2]
        if b"/" in v:
            d = int(v.split(b"/")[1])
            assert d & (d - 1) == 0, v   # a power of two
    run("compare", p("elim_d.bin"), p("expected.bin"), "--tol", "1e-12")
    run("compare", p("elim_d.bin"), p("expected.bin"), "--tol", "1e-16", expect=1)
    run("compare", p("elim_d.bin"), p("expected.bin"), expect=1)
    # rounding: exact where representable, nearest otherwise
    value = lambda ms: Fraction(ms[0], 1 << ms[1]) if ms[1] > 0 else Fraction(ms[0] << -ms[1])
    assert su2elim.round_dyadic(3, 4, 40) == (3, 2) and su2elim.round_dyadic(-5, 1, 40) == (-5, 0)
    assert value(su2elim.round_dyadic(3 << 70, 1, 8)) == 3 << 70 and su2elim.round_dyadic(1, 3, 4) == (11, 5)
    for n, d, bits in ((1, 3, 53), (-22, 7, 53), (10**40 + 1, 7, 53), (1, 10**30, 53), (2**200 + 1, 3**90, 53)):
        got = value(su2elim.round_dyadic(n, d, bits))
        assert got == Fraction(n / d), (n, d)   # 53 bits, ties to even: the IEEE double of the quotient
        assert abs(got / Fraction(n, d) - 1) <= Fraction(1, 2**bits)
    print("ALL TESTS PASSED" + (" (with the SparseRREF binary)" if binary else " (built-in reduction)"))


if __name__ == "__main__":
    main()
