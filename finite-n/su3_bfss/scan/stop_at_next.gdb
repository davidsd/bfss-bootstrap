# 2026-11-29: end a running sdpa_dd (my copy, built with -g) at its next iteration check, so that it
# prints its last iterate and writes SDPA_SOL_DUMP: the iteration limit of pinpal() set to 1.
set pagination off
thread 1
python
f = gdb.selected_frame()
while f is not None and (f.name() is None or 'pinpal' not in f.name()):
    f = f.older()
if f is None:
    print("pinpal frame not found: nothing changed")
else:
    f.select()
    for e in ("pIteration", "param.maxIteration", "param.epsilonDash", "phase.value"):
        try:
            gdb.execute("print " + e)
        except gdb.error as err:
            print(e, ":", err)
    gdb.execute("set var param.maxIteration = 1")
    gdb.execute("print param.maxIteration")
end
detach
