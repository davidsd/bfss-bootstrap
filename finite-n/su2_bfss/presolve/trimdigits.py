#!/usr/bin/env python3
# SU(2) runs 2026-11-28: an SDPA sparse file with its numbers cut to N significant digits (for a transfer and a
# solve at N digits or fewer): trimdigits.py IN OUT N. The comment, sizes and structure lines are copied.
import sys
src, dst, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
def cut(tok):
    if "e" in tok or "E" in tok:
        m, e = tok.replace("E", "e").split("e")
    else:
        m, e = tok, None
    neg = m.startswith("-"); m = m.lstrip("+-")
    if "." in m:
        a, b = m.split(".")
        digits = (a + b).lstrip("0")
        keep = n + (len(a + b) - len(digits))          # leading zeros are not significant
        m = (a + "." + b)[: keep + 1] if len(a + b) > keep else a + "." + b
    return ("-" if neg else "") + m + ("e" + e if e is not None else "")
with open(src) as fi, open(dst + ".tmp", "w", buffering=1 << 22) as fo:
    for i, line in enumerate(fi):
        if i < 4:
            fo.write(line)
        elif i == 4:
            fo.write(" ".join(cut(t) for t in line.split()) + "\n")
        else:
            a = line.split()
            fo.write("%s %s %s %s %s\n" % (a[0], a[1], a[2], a[3], cut(a[4])))
import os
os.replace(dst + ".tmp", dst)
