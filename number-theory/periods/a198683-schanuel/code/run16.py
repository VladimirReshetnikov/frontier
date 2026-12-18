import sys, time, resource; sys.set_int_max_str_digits(0)
from param_engine import *
N=int(sys.argv[1]); t0=time.time()
eng, levels, reps, counts, cbl, logs = run(N, 800)
print("engine time", round(time.time()-t0,1), "maxrss MB", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024, flush=True)
U=[]; certify_keys(eng, levels[N], U)
M=[]; print("monos", certify_monomials(eng, M))
pairs=[]; seen=set()
for K,K2 in U:
    if (K2,K) in seen: continue
    seen.add((K,K2)); pairs.append((K,K2))
inf=[p for p in pairs if infinite_unknowns(eng,[p[0][1],p[1][1]])]
print(f"n={N}: formal classes={counts[N]} unknowns={len(eng.mu)} (non-finite enclosures: {sum(1 for u in eng.mu if not u['ball'].is_finite())})")
print("undecided key pairs:", len(pairs), "of which involve an unknown with no finite enclosure:", len(inf))
print("undecided monomial coincidences:", len(M), "involving non-finite enclosures:", sum(1 for x in M if infinite_unknowns(eng,[x[1]]+([x[2]] if len(x)>2 else []))))
cl=set(); 
for K,K2 in pairs: cl.add(K); cl.add(K2)
print("classes touched by undecided pairs:", len(cl))
# matching-style lower bound: each undecided pair can merge at most two classes into one
par={}
def f(x):
    while par.setdefault(x,x)!=x: x=par[x]
    return x
for a,b in pairs: par[f(a)]=f(b)
from collections import defaultdict
cc=defaultdict(set)
for x in list(par): cc[f(x)].add(x)
comps=list(cc.values())
print("components:", len(comps), "lower bound (each component could collapse to 1):", counts[N]-sum(len(c)-1 for c in comps))
print("total", round(time.time()-t0,1))
