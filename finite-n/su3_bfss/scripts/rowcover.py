# rowcover.py FILE... (2026-11-28): headers of MQMGROW1 row files (probe, hash, ne): prints
# "cover: R records, P distinct probes, M probes with 2+ hashes" over all files' (probe, hash) pairs. A probe with two
# hashes has a phase-0 check row and a phase-1 row; complete = P equals the sector's probe count.
import sys, struct, os, collections
by = collections.defaultdict(set)
for p in sys.argv[1:]:
    if not os.path.exists(p): continue
    n = os.path.getsize(p); f = open(p, 'rb')
    if f.read(8) != b'MQMGROW1' or n < 32: continue
    q, h, ne = struct.unpack('<3Q', f.read(24)); L = (ne + 4) * 8; f.seek(8)
    while f.tell() + L <= n:
        pos = f.tell(); q, h, e = struct.unpack('<3Q', f.read(24)); by[q].add(h); f.seek(pos + L)
print('cover: %d records, %d distinct probes, %d probes with 2+ hashes' % (sum(len(v) for v in by.values()), len(by), sum(len(v) > 1 for v in by.values())))
