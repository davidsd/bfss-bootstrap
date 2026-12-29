#!/usr/bin/env python3
"""elimround.py IN OUT --digits D [-t T]

An elimination payload of the mqm_bootstrap engine (MQM_SAVE_ELIM) with every coefficient of its solved map rounded to D
significant decimal digits, written as an exact dyadic rational (integer over a power of two, as `su2elim.py import
--digits`); every other section is copied. For levels whose exact map is too large to project a Gram with (SU(2) L16:
numerators and denominators to ~110,000 bits). Standard library only; the solved section is streamed, T processes.
"""
import argparse
import multiprocessing as mp
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import su2elim as S  # noqa: E402  (the payload container, round_dyadic; lifts CPython's digit limit)


def _round_batch(args):
    lines, bits = args
    out = []
    nb = db = 0
    for line in lines:
        k, f, v = line.split(b"\t")
        num, _, den = v.partition(b"/")
        n = int(num)
        d = int(den) if den else 1
        if n.bit_length() > nb:
            nb = n.bit_length()
        if d.bit_length() > db:
            db = d.bit_length()
        if n == 0:
            continue  # an explicit zero is no entry
        m, s = S.round_dyadic(n, d, bits)
        nv = b"%d/%d" % (m, 1 << s) if s > 0 else b"%d" % (m << -s)
        out.append(b"%s\t%s\t%s\n" % (k, f, nv))
    return b"".join(out), len(out), nb, db


def _batches(path, bits, target=32 << 20):
    cur, size = [], 0
    for line in S.section_lines(path, "solved"):
        cur.append(line)
        size += len(line)
        if size >= target:
            yield cur, bits
            cur, size = [], 0
    if cur:
        yield cur, bits


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("src")
    ap.add_argument("dst")
    ap.add_argument("--digits", type=int, required=True)
    ap.add_argument("-t", "--threads", type=int, default=1)
    a = ap.parse_args()
    t0 = time.time()
    bits = S.digits_to_bits(a.digits)
    start, length = S.locate(a.src, "solved")
    with open(a.src, "rb") as f:
        f.seek(start)
        header = f.readline(min(length, 1 << 16))
    body = a.dst + ".solved.tmp"
    entries = nb = db = 0
    with open(body, "wb", buffering=1 << 22) as out, mp.Pool(max(1, a.threads)) as pool:
        out.write(header)
        for text, count, n1, d1 in pool.imap(_round_batch, _batches(a.src, bits), chunksize=1):
            out.write(text)
            entries += count
            nb, db = max(nb, n1), max(db, d1)
    with open(a.dst + ".tmp", "wb") as out:
        for name, at, size in S.section_table(a.src):
            if name == "solved":
                out.write(S.section_header(name, os.path.getsize(body)))
                with open(body, "rb") as b:
                    while True:
                        chunk = b.read(1 << 24)
                        if not chunk:
                            break
                        out.write(chunk)
            else:
                out.write(S.section_header(name, size))
                with open(a.src, "rb") as f:
                    f.seek(at)
                    left = size
                    while left > 0:
                        chunk = f.read(min(left, 1 << 24))
                        out.write(chunk)
                        left -= len(chunk)
    os.replace(a.dst + ".tmp", a.dst)
    os.remove(body)
    S.say("elimround: %d entries rounded to %d digits = %d bits (relative error at most 2^-%d); the exact map's largest "
          "numerator %d bits, denominator %d bits; %s %.2f GB -> %s %.2f GB, %.0f s"
          % (entries, a.digits, bits, bits, nb, db, a.src, os.path.getsize(a.src) / 1e9, a.dst,
             os.path.getsize(a.dst) / 1e9, time.time() - t0))
    return 0


if __name__ == "__main__":
    sys.exit(main())
