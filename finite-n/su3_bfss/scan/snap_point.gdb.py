# snap_point.gdb.py (2026-11-29): the current iterate of a running sdpa_dd (my copy, built with -g) written
# as a solution dump (the format of SDPA_SOL_DUMP / SDPA_INIT_SOL), read from the process's memory. Read-only for the
# process: it is stopped for the few seconds of the copy. For binaries without SDPA_CKPT (k8) and for an iterate
# wanted now. The copy is taken only while the main thread is inside the Schur complement (frames with "bMat"), where
# the point is not being changed; otherwise nothing is written (try again a few seconds later).
# usage: gdb -p PID -batch -ex "python OUT='/path/file.sol'" -x snap_point.gdb.py
import array
import os
import gdb

gdb.execute("set pagination off")
gdb.execute("thread 1")
names = []
f = gdb.selected_frame()
fp = None
while f is not None:
    n = f.name() or "?"
    names.append(n)
    if fp is None and "pinpal" in n:
        fp = f
    f = f.older()
inside = any("bMat" in n for n in names) and not any("Solutions::update" in n or "printLastInfo" in n for n in names)
if fp is None or not inside:
    print("SNAP: not taken (main thread in: %s)" % " < ".join(names[:8]))
else:
    fp.select()
    inf = gdb.selected_inferior()
    pt = gdb.parse_and_eval("currentPt")
    nsdp, nlp, m = int(pt["xMat"]["SDP_nBlock"]), int(pt["xMat"]["LP_nBlock"]), int(pt["yVec"]["nDim"])
    sizes = [int(pt["xMat"]["SDP_block"][l]["nRow"]) for l in range(nsdp)]
    info = {}
    for e in ("pIteration", "mu.current.x[0]", "currentRes.normDualMat.x[0]", "currentRes.normPrimalVec.x[0]", "phase.value"):
        try:
            info[e] = str(gdb.parse_and_eval(e))
        except gdb.error as err:
            info[e] = "?"
    tmp = OUT + ".tmp"
    with open(tmp, "wb") as w:
        w.write(b"SDPADD-SOL-1\n\0\0\0")
        array.array("q", [m, nsdp, nlp]).tofile(w)
        array.array("q", sizes).tofile(w)
        y = array.array("d", bytes(inf.read_memory(int(pt["yVec"]["ele"]), 16 * m)))
        array.array("d", [-t for t in y]).tofile(w)             # xVec = -yVec (REVERSE_PRIMAL_DUAL)
        for name in ("zMat", "xMat"):                            # the dump's xMat is the solver's zMat, its yMat the xMat
            M = pt[name]
            assert int(M["SDP_nBlock"]) == nsdp and int(M["LP_nBlock"]) == nlp
            for l in range(nsdp):
                B = M["SDP_block"][l]
                assert int(B["nRow"]) == sizes[l] and int(B["type"]) == 0, (l, int(B["nRow"]), int(B["type"]))
                w.write(bytes(inf.read_memory(int(B["de_ele"]), 16 * sizes[l] * sizes[l])))
            if nlp:
                w.write(bytes(inf.read_memory(int(M["LP_block"]), 16 * nlp)))
    os.replace(tmp, OUT)
    print("SNAP: written %s (%d bytes): m %d, %d SDP blocks, %d LP entries; iteration %s, mu %s, matrix residual %s, vector residual %s, phase %s" % (
        OUT, os.path.getsize(OUT), m, nsdp, nlp, info["pIteration"], info["mu.current.x[0]"], info["currentRes.normDualMat.x[0]"],
        info["currentRes.normPrimalVec.x[0]"], info["phase.value"]))
gdb.execute("detach")
