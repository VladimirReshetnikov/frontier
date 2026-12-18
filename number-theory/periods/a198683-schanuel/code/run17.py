import sys, time, resource; sys.set_int_max_str_digits(0)
from param_engine import *
t0=time.time()
try:
    eng, levels, reps, counts, cbl, logs = run(17, 800)
    print("counts", [counts[n] for n in sorted(counts)])
except Exception as e:
    print("STOPPED:", type(e).__name__, e)
print("time", round(time.time()-t0,1), "maxrss MB", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024, flush=True)
