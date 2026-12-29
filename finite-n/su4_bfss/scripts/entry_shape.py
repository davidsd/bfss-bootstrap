import struct, sys, glob, os
def shape(path):
    f = open(path, 'rb')
    def u(): return struct.unpack('<Q', f.read(8))[0]
    def i(): return struct.unpack('<q', f.read(8))[0]
    assert f.read(8) == b'MQMKEYS1'
    lab = f.read(u()).decode(); nc = u(); f.seek(8*nc, 1)
    ch = i(); nm = u(); f.seek(8*nm, 1)
    cand = i(); pts = i(); f.read(8)
    nv = u(); vlen = set()
    for _ in range(nv):
        L = u(); vlen.add(L); f.seek(8*L, 1)
    meth = i(); npv = u()
    for _ in range(npv):
        nl = u()
        for _ in range(nl): f.seek(8*u(), 1)
    npp = u()
    return lab, ch, meth, npv, npp, nv, sorted(vlen)[:2], os.path.getsize(path)
for p in sorted(glob.glob(sys.argv[1] + '/keys_*.bin')):
    lab, ch, meth, npv, npp, nv, vl, sz = shape(p)
    if ch >= 1000: print(f"{lab:18s} r={ch:6d} method={meth} pivots={npv:6d} points={npp:5d} values={nv}x{vl} {sz/1e9:.2f}GB {os.path.basename(p)[:21]}")
