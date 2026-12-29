#!/usr/bin/env python3
"""certsdp.py (2026-12-02): the infeasibility certificate of an export with the smallest weighted trace,
to find the blocks that carry the contradiction (SU(4) L11).
Export (kx/problem_exact.dat-s): X = sum_j F_j z_j - F_0 >= 0. Certificate: Y >= 0 with F_j.Y = 0 (j = 1..m) and
F_0.Y = 1 (then X.Y = -1 < 0 for every z). The SDP written here, in SDPA form with m + 1 variables,
F'_j = F_j, F'_{m+1} = F_0, F'_0 = -W, c' = e_{m+1}:
    primal  min s : sum_j F_j x_j + s F_0 + W >= 0        dual  max -W.Y : F_j.Y = 0, F_0.Y = 1, Y >= 0
has an interior on both sides when the export has no recession direction left (x = 0, s = 0 gives W > 0).
W = diag(omega_b w_i): w_i = sqrt(sum_j F_j[i,i]^2) is the row's own scale (W.Y does not change when a row is rescaled),
omega_b a weight per block: 1 at first, then 1 / (tau_b + eps) with tau_b the block's share of W.Y (reweighting: a
certificate on few blocks), or BIG outside a set S (a certificate on S alone exists iff the optimum stays on S).
  prep KX WORK                          body.txt (matrix 0 renamed m + 1), meta.npz (sizes, w, F_0)
  make WORK TAG [OMEGA.txt]             prob_TAG.dat-s
  read KX WORK TAG RESULT [EPS 1e-3]    table by block; share_TAG.txt, omega_TAG.txt (the next weights)
  hard WORK SHARE.txt THR OUT.txt [BIG 1e8] [DROP b1,b2,..]   weights 1 on the blocks with share > THR (less DROP), BIG off
  judge SHARE.txt OMEGA.txt [THR 1e-6]  exit 0 if the certificate's share on the blocks at weight > 1 is below THR
"""
import re, sys
import numpy as np


def prep(kx, work):
    with open(kx + "/problem_exact.dat-s") as f, open(work + "/body.txt", "w") as o:
        f.readline()
        m = int(f.readline().split()[0]); nb = int(f.readline().split()[0])
        sizes = [abs(int(x)) for x in f.readline().split()]
        f.readline()
        assert len(sizes) == nb
        w2 = [np.zeros(s) for s in sizes]
        f0 = []
        pre = str(m + 1) + " "
        n = 0
        for line in f:
            t = line.split()
            if len(t) != 5:
                continue
            n += 1
            if t[2] == t[3]:
                w2[int(t[1]) - 1][int(t[2]) - 1] += float(t[4]) ** 2
            if t[0] == "0":
                f0.append((int(t[1]), int(t[2]), int(t[3]), float(t[4])))
                o.write(pre + line[2:])
            else:
                o.write(line)
    w = np.concatenate([np.sqrt(x) for x in w2])
    zero = int((w == 0).sum())
    np.savez(work + "/meta.npz", m=m, sizes=np.array(sizes), w=w, f0=np.array(f0))
    print(f"prep: m {m}, {nb} blocks, {sum(sizes)} rows, {n} entries, {len(f0)} of F_0; row scales {w[w > 0].min():.3e} .. {w.max():.3e}, {zero} rows without a diagonal")


def load(work):
    M = np.load(work + "/meta.npz")
    sizes = M["sizes"].tolist()
    off = np.concatenate([[0], np.cumsum(sizes)])
    return int(M["m"]), sizes, off, M["w"], M["f0"]


def make(work, tag, omega_file=None):
    m, sizes, off, w, _ = load(work)
    om = np.ones(len(sizes)) if omega_file is None else np.loadtxt(omega_file)
    assert len(om) == len(sizes)
    with open(work + f"/prob_{tag}.dat-s", "w") as o:
        o.write(f'"certsdp {tag}: min s, sum F_j x_j + s F_0 + W >= 0"\n{m + 1}\n{len(sizes)}\n' + " ".join(str(s) for s in sizes) + "\n")
        o.write(" ".join(["0"] * m + ["1"]) + "\n")
        for b, s in enumerate(sizes):
            for i in range(s):
                v = om[b] * (w[off[b] + i] if w[off[b] + i] > 0 else 1.0)
                o.write(f"0 {b + 1} {i + 1} {i + 1} {-v:.17e}\n")
        with open(work + "/body.txt") as f:
            while True:
                buf = f.read(1 << 24)
                if not buf:
                    break
                o.write(buf)
    print(f"make {tag}: block weights {om.min():.3e} .. {om.max():.3e}")


def read(kx, work, tag, res, eps=1e-3):
    m, sizes, off, w, f0 = load(work)
    txt = open(res).read()
    if "yMat =" not in txt:
        print(f"read {tag}: no yMat in {res} (the solve failed)"); sys.exit(2)
    g = lambda name: (re.search(name + r"\s*=\s*(\S+)", txt) or [None, "?"])[1]
    y = txt.split("yMat =")[1]
    nums = np.array([float(t) for t in re.findall(r"[-+]\d\.\d+e[-+]\d+", y)])
    need = sum(s * s for s in sizes)
    assert len(nums) >= need, (len(nums), need)
    lab = {}
    for l in open(kx + "/blocks.map"):
        t = l.rstrip("\n").split("\t")
        lab[int(t[0])] = (t[1], t[3] if len(t) > 3 else "")
    at = 0
    tau = np.zeros(len(sizes)); f0y = np.zeros(len(sizes)); rank = np.zeros(len(sizes), int); top = np.zeros(len(sizes))
    Ys = []
    for b, s in enumerate(sizes):
        Y = nums[at:at + s * s].reshape(s, s); at += s * s
        Ys.append(Y)
        wb = np.where(w[off[b]:off[b + 1]] > 0, w[off[b]:off[b + 1]], 1.0)
        tau[b] = float((wb * np.diag(Y)).sum())
        ev = np.linalg.eigvalsh((Y * np.sqrt(wb)[:, None]) * np.sqrt(wb)[None, :])
        top[b] = ev[-1]
    for b1, i, j, v in f0:
        b = int(b1) - 1
        f0y[b] += v * Ys[b][int(i) - 1, int(j) - 1] * (1 if i == j else 2)
    tot = tau.sum(); gtop = top.max()
    for b, s in enumerate(sizes):
        wb = np.where(w[off[b]:off[b + 1]] > 0, w[off[b]:off[b + 1]], 1.0)
        ev = np.linalg.eigvalsh((Ys[b] * np.sqrt(wb)[:, None]) * np.sqrt(wb)[None, :])
        rank[b] = int((ev > 1e-6 * gtop).sum())
    share = tau / tot
    print(f"read {tag}: phase {g('phase.value')} iterations {g('Iteration')} objP {g('objValPrimal')} objD {g('objValDual')} p.feas {g('p.feas.error')} d.feas {g('d.feas.error')}")
    print(f"  W0.Y = {tot:.6e}; F_0.Y = {f0y.sum():.6e}; blocks with share > 1e-2: {(share > 1e-2).sum()}, > 1e-4: {(share > 1e-4).sum()}, > 1e-6: {(share > 1e-6).sum()}, > 1e-9: {(share > 1e-9).sum()} of {len(sizes)}")
    order = np.argsort(-share)
    cum = 0.0
    for b in order[:45]:
        cum += share[b]
        print(f"  block {b + 1:4d} (orig {lab.get(b + 1, ('?', ''))[0]:>4s}) size {sizes[b]:4d} share {share[b]:.3e} cum {cum:.6f} rank {rank[b]:3d} F0.Y {f0y[b]:+.3e}  {lab.get(b + 1, ('', ''))[1]}")
    np.savetxt(work + f"/share_{tag}.txt", share)
    np.savetxt(work + f"/omega_{tag}.txt", 1.0 / (share + eps))


def hard(work, share_file, thr, out, big=1e8, drop=""):
    share = np.loadtxt(share_file)
    om = np.where(share > thr, 1.0, big)
    dropped = [int(x) for x in drop.split(",") if x]
    for b in dropped:
        om[b - 1] = big
    np.savetxt(out, om)
    print(f"hard: {int((om == 1.0).sum())} blocks kept (share > {thr}, dropped {dropped}), the rest at weight {big:g}; kept: " + ",".join(str(b + 1) for b in np.nonzero(om == 1.0)[0]))


def judge(share_file, omega_file, thr=1e-6):
    share = np.loadtxt(share_file); om = np.loadtxt(omega_file)
    off = float(share[om > 1.0].sum())
    print(f"judge: share on the {int((om > 1.0).sum())} heavy blocks {off:.3e} (threshold {thr:g}); kept {int((om <= 1.0).sum())}")
    sys.exit(0 if off < thr else 1)


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "prep":
        prep(a[2], a[3])
    elif a[1] == "make":
        make(a[2], a[3], a[4] if len(a) > 4 else None)
    elif a[1] == "read":
        read(a[2], a[3], a[4], a[5], float(a[6]) if len(a) > 6 else 1e-3)
    elif a[1] == "judge":
        judge(a[2], a[3], float(a[4]) if len(a) > 4 else 1e-6)
    elif a[1] == "hard":
        hard(a[2], a[3], float(a[4]), a[5], float(a[6]) if len(a) > 6 else 1e8, a[7] if len(a) > 7 else "")
