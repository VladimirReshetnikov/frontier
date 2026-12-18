import sys,time; sys.set_int_max_str_digits(0)
from param_engine import run, certify_keys, certify_monomials, infinite_unknowns
t=time.time(); eng, levels, reps, counts, cbl, logs = run(15, 800, verbose=False)
print("engine", round(time.time()-t,1))
M=[]; print("monos", certify_monomials(eng, M), "undecided", len(M))
print("unknowns", len(eng.mu), "nonfinite", sum(1 for u in eng.mu if not u['ball'].is_finite()))
print("by level", {n: sum(1 for u in eng.mu if u['node'][0]==n) for n in range(12,16)})
print("flags", [f for f in eng.flags if f[0]!='unknown-branch'])
for n in (13,14,15):
    U=[]; print(n, certify_keys(eng, levels[n], U), len(U))
