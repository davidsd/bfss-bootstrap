#!/usr/bin/env python3
"""k12_summary.py (2026-12-03): tables from a run folder of su4keys12*.sb (the key sectors of SU(4) L12).
  k12_summary.py RUNDIR            per sector: rank, state, wall, busy threads, phases, points, peak resident size
  k12_summary.py RUNDIR curve K    task K's progress lines: time, kept, draws, columns, phase times
Reads t<k>.err (MQM_KEYS_PHASES lines `pivots r=..` / `pivots done r=..`, `keys: fill: sector ..`), tasks.txt, samples.log.
"""
import glob, os, re, sys

PH = ["price", "build", "addcol", "evalmono", "evalpts", "echelon", "tail", "stallpts", "finish"]


def lines_of(path):
    out = []
    cur = None
    for l in open(path, errors="replace"):
        m = re.match(r"keys: sector (.+) read by method", l)
        if m:
            cur = m.group(1)
        m = re.match(r"pivots (done )?r=(\d+): kept (\d+), draws (\d+)(?:, rounds (\d+))?, stalls (\d+)(?:, tail monomials (\d+))?, columns (\d+)(?: \((\d+) points\))?, ([\d.]+) s, cpu ([\d.]+) s \(([\d.]+) busy\)(.*)", l)
        if m:
            ph = {k: float(v) for k, v in re.findall(r"(\w+) ([\d.]+)", m.group(13))}
            out.append(dict(done=bool(m.group(1)), r=int(m.group(2)), kept=int(m.group(3)), draws=int(m.group(4)), stalls=int(m.group(6)),
                            cols=int(m.group(8)), pts=int(m.group(9)) if m.group(9) else None, wall=float(m.group(10)), cpu=float(m.group(11)),
                            busy=float(m.group(12)), ph=ph, label=cur))
        m = re.match(r"keys: fill: sector \d+ of \d+, (.+): rank (\d+), (\w+), (\d+) draws, ([\d.]+) s", l)
        if m and out and out[-1]["r"] == int(m.group(2)):
            out[-1]["label"] = m.group(1); out[-1]["saved"] = True; out[-1]["method"] = m.group(3)
    return out


def peak_of(path):
    m = re.search(r"Maximum resident set size \(kbytes\): (\d+)", open(path, errors="replace").read())
    return int(m.group(1)) / 1048576 if m else None


def rss_by_label(run):
    best = {}
    p = run + "/samples.log"
    if not os.path.exists(p):
        return best
    for l in open(p, errors="replace"):
        m = re.match(r"\s+pid (\d+) rss ([\d.]+) GB thr \d+ cpu \S+ et \d+(?: \[(.*)\])?", l)
        if m and m.group(3):
            best[m.group(3)] = max(best.get(m.group(3), 0.0), float(m.group(2)))
    return best


def main():
    run = sys.argv[1]
    tasks = [l.split(None, 2) for l in open(run + "/tasks.txt") if l.strip() and not l.lstrip().startswith("#")]
    if len(sys.argv) > 3 and sys.argv[2] == "curve":
        k = int(sys.argv[3])
        print("wall_s kept draws cols stalls busy " + " ".join(PH))
        for d in lines_of(f"{run}/t{k}.err"):
            print(d["wall"], d["kept"], d["draws"], d["cols"], d["stalls"], d["busy"], " ".join(str(d["ph"].get(p, 0)) for p in PH))
        return
    rss = rss_by_label(run)
    print(f"{'task':>4} {'sector':<18} {'rank':>6} {'kept':>6} {'state':<8} {'wall s':>8} {'busy':>5} {'draws':>7} {'cols':>6} {'pts':>5} {'stalls':>6} {'peak GB':>7}  phases (s)")
    for k, t in enumerate(tasks):
        f = f"{run}/t{k}.err"
        if not os.path.exists(f):
            print(f"{k:>4} {t[2].strip()[:18]:<18} not started"); continue
        L = lines_of(f)
        rc = open(f"{run}/t{k}.rc").read().strip() if os.path.exists(f"{run}/t{k}.rc") else "run"
        # the last line of every sector of the task (a task's sectors differ in rank, or are told apart by their saved line)
        table = {}
        if os.path.exists(run + "/table.txt"):
            for l in open(run + "/table.txt"):
                a, _, b = l.strip().rpartition("=")
                table[a] = int(b)
        labs = [x for x in t[2].strip().split(";") if x]
        last = {}
        for d in L:
            key = (d["r"], d["label"] if d.get("saved") else None)
            if d.get("saved"):
                last.pop((d["r"], None), None)
            last[key] = d
        pk = peak_of(f)
        for (r, lab), d in last.items():
            if lab is None:
                cand = [x for x in labs if table.get(x) == r and (r, x) not in last]
                lab = cand[0] if cand else t[2].strip()
            state = "saved" if d.get("saved") else "running" if rc == "run" else f"rc {rc}" if rc != "0" else "unsaved"
            ph = " ".join(f"{p} {d['ph'][p]:.0f}" for p in PH if d["ph"].get(p, 0) >= 0.5)
            print(f"{k:>4} {lab[:18]:<18} {r:>6} {d['kept']:>6} {state:<8} {d['wall']:>8.0f} {d['busy']:>5.1f} {d['draws']:>7} {d['cols']:>6} {str(d['pts'] if d['pts'] is not None else '-'):>5} {d['stalls']:>6} {(f'{pk:.1f}' if pk and len(labs) == 1 else '-'):>7}  {ph}")
    if rss:
        print("peak resident size by process (samples):", ", ".join(f"[{k}] {v:.1f} GB" for k, v in rss.items()))


if __name__ == "__main__":
    main()
