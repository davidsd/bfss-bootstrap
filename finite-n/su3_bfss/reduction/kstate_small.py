#!/usr/bin/env python3
"""kstate_small.py (2026-11-29): the small fields of a kfr2 state (format 2) without loading its blocks.
The state is one pickled dict whose last entries (free_keys, blocks) hold ~all of its 86 GB at SU(3) L12; the fields
before them (K, unit, cuts, cx, cy, obs_x, obs_y, stats, tag) sit in the first kilobytes. The pure-Python unpickler is
run until it reads the key "free_keys"; what it has on its stack by then are those fields.
usage: kstate_small.py KFR_STATE.pkl OUT.pkl      (prints them; OUT.pkl = the dict of the small fields)"""
import pickle
import sys


class Stop(Exception):
    pass


class U(pickle._Unpickler):
    dispatch = dict(pickle._Unpickler.dispatch)


def _wrap(op):
    orig = pickle._Unpickler.dispatch[op]

    def f(self):
        orig(self)
        if self.stack and isinstance(self.stack[-1], str) and self.stack[-1] in ("free_keys", "blocks"):
            raise Stop
    return f


for _op in (pickle.SHORT_BINUNICODE[0], pickle.BINUNICODE[0], pickle.BINUNICODE8[0], pickle.UNICODE[0]):
    U.dispatch[_op] = _wrap(_op)

with open(sys.argv[1], "rb") as f:
    u = U(f)
    try:
        u.load()
        raise SystemExit("the whole pickle was read: not a kfr2 state?")
    except Stop:
        s = u.stack
d = dict(zip(s[0:-1:2], s[1:-1:2]))
assert s[-1] == "free_keys" and d.get("format") == 2 and {"K", "unit", "cuts", "cx", "cy", "obs_x", "obs_y"} <= set(d), list(d)
for k, v in d.items():
    t = repr(v)
    print(f"{k}: {t if len(t) < 300 else t[:300] + ' ...'}")
with open(sys.argv[2], "wb") as w:
    pickle.dump(d, w)
