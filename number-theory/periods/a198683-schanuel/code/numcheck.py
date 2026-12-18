"""Numerical consistency of the formal merges: members of one class must have overlapping
Arb enclosures of their values (checked where the enclosure is finite)."""
import sys, time
sys.set_int_max_str_digits(0)
from collections import defaultdict
from flint import acb, ctx
from param_engine import run
N = int(sys.argv[1]); prec = int(sys.argv[2])
t0 = time.time()
eng, levels, reps, counts, cbl, logs = run(N, 800, verbose=False)
ctx.prec = prec
vals = {1: [acb(0, 1)]}
for n in range(2, N + 1):
    vals[n] = [None] * len(levels[n])
    cls = defaultdict(list)
    for (k, ia, ib, key, new) in cbl[n]:
        a = vals[k][ia]; b = vals[n - k][ib]
        v = (b * a.log()).exp()
        cls[key].append(v)
    bad = 0; checked = 0; finite = 0
    for j, key in enumerate(levels[n]):
        vs = cls[key]; vals[n][j] = vs[0]
        fin = [v for v in vs if v.is_finite() and v.rad() < 1e-30 * (abs(v).mid() + 1e-300)]
        if fin: finite += 1
        for v in fin[1:]:
            checked += 1
            if not v.overlaps(fin[0]): bad += 1
    print(f"n={n}: classes={len(levels[n])} with-finite-rep={finite} member-pairs-checked={checked} inconsistent={bad} t={time.time()-t0:.0f}s", flush=True)
