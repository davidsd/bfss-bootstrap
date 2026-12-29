# logic test of svnext.py: a tilted ellipse (and a shape with a corner and a flat side) with exact support functions
import json, math, subprocess, sys, os
from fractions import Fraction
import mpmath as mp
mp.mp.prec = 400
HERE = sys.argv[1]; out = sys.argv[2]; shape = sys.argv[3]; target = int(sys.argv[4])
X0, Y0 = mp.mpf("0.28257975"), mp.mpf("0.37728273")
if shape == "ellipse":      # semi-axes along directions at 35 degrees, aspect 6, sizes like the L16 island
    ang = mp.radians(35); A, B = mp.mpf("6e-7"), mp.mpf("1e-7")
    def support(a, b):
        ca, sa = mp.cos(ang), mp.sin(ang)
        p, q = a * ca + b * sa, -a * sa + b * ca
        r = mp.sqrt((A * p) ** 2 + (B * q) ** 2)
        tx, ty = A * A * p / r, B * B * q / r          # touching point in the ellipse frame
        return r + a * X0 + b * Y0, X0 + tx * ca - ty * sa, Y0 + tx * sa + ty * ca
else:                       # convex hull of a half disc and a point: a corner and two flat sides
    R = mp.mpf("4e-7")
    V = [(mp.mpf(0), -2 * R)]
    def support(a, b):
        n = mp.sqrt(a * a + b * b)
        best = None
        cands = [(R * a / n, R * b / n)] if b >= 0 else [(R * mp.sign(a) if a != 0 else R, mp.mpf(0))]
        for (x, y) in cands + V + [(R, mp.mpf(0)), (-R, mp.mpf(0))]:
            v = a * x + b * y
            if best is None or v > best[0]:
                best = (v, x, y)
        return best[0] + a * X0 + b * Y0, X0 + best[1], Y0 + best[2]
s = lambda v: mp.nstr(v, 40, min_fixed=1, max_fixed=0)
def line(k, n, sx, sy):
    fr = Fraction(k, n) % 1; q = fr * 4; th = 2 * mp.pi * fr
    co = {0: 1, 1: 0, 2: -1, 3: 0}[int(q)] if q.denominator == 1 else mp.cos(th)
    si = {0: 0, 1: 1, 2: 0, 3: -1}[int(q)] if q.denominator == 1 else mp.sin(th)
    a, b = mp.mpf(co) / sx, mp.mpf(si) / sy
    h, x, y = support(a, b)
    return {"k": k, "angles": n, "phase": "pdOPT", "a": float(a), "b": float(b), "bound": float(h), "x": float(x),
            "y": float(y), "a_hp": s(a), "b_hp": s(b), "bound_hp": s(h), "x_hp": s(x), "y_hp": s(y)}
sx = mp.mpf("8.34337840e-07")
rows = [line(1, 4, sx, 1), line(3, 4, sx, 1), line(0, 1, sx, 1), line(1, 2, sx, 1)]
sy = mp.mpf(rows[0]["bound_hp"]) / mp.mpf(rows[0]["b_hp"]) - mp.mpf(rows[1]["bound_hp"]) / mp.mpf(rows[1]["b_hp"])
open(out, "w").write("".join(json.dumps(r) + "\n" for r in rows))
while True:
    o = subprocess.run([sys.executable, os.path.join(HERE, "svnext.py"), out, "--target", str(target)], capture_output=True, text=True)
    t = o.stdout.split()
    if not t or t[0] != "NEXT":
        print(o.stdout.strip(), o.stderr.strip()[-300:]); break
    if int(t[4]) in (4, 8, 12, 16, 24, 32, 48):
        print(o.stdout.strip())
    open(out, "a").write(json.dumps(line(int(t[1]), int(t[2]), sx, sy)) + "\n")
