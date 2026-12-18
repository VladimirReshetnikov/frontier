"""Certification and cross-checks for the formal run (see paper, Section 4)."""
import sys, csv, json, time
from collections import defaultdict
sys.set_int_max_str_digits(0); csv.field_size_limit(10**9)
from flint import acb, arb, ctx
from schanuel_a198683 import run
D, prec = sys.argv[1], int(sys.argv[2])
t0=time.time()
eng, levels, reps, counts, cands, logs = run(12, prec, verbose=False)
print("counts", counts, "time", round(time.time()-t0,1))
ms = sorted(eng.margins, key=lambda t: t[1])
print("branch logs certified:", len(eng.margins), "smallest margins (node, dist of Im Log/pi from +-1):", ms[:5])
# numeric exponent and value for every n=12 candidate
Enum = [eng.ring_num(c['E']) for c in cands]
tsv = list(csv.DictReader(open(f"{D}/a198683-n12-candidates.tsv"), delimiter='\t'))
worst = 0
for i,(t,e) in enumerate(zip(tsv,Enum)):
    if i==57: continue
    r = float(e.real.mid()); s = float(t['re_e_sig'])
    rel = abs(r-s)/max(1e-300,abs(s)) if s!=0 else abs(r)
    worst = max(worst, rel if abs(s)>1e-12 else 0)
print("max rel. deviation of Re(E) from corpus 6-digit signatures (excluding 57):", worst)
print("candidate 57: Re(E) =", Enum[57].real.str(10), "  corpus:", tsv[57]['re_e_sig'])
# class representatives
cls = defaultdict(list)
for i,c in enumerate(cands): cls[c['key']].append(i)
keys = list(cls)
# every member of a class: balls of exp(E) must overlap (sanity; equality is exact)
vals = {}
for i,c in enumerate(cands):
    if i==57: continue
    vals[i] = Enum[i].exp()
bad=0
for k,mem in cls.items():
    m=[x for x in mem if x!=57]
    for x in m[1:]:
        if not vals[m[0]].overlaps(vals[x]): bad+=1
print("intra-class numeric inconsistencies:", bad)
# pairwise numeric separation of class representatives
repr_ = [cls[k][0] for k in keys if cls[k][0]!=57]
assert len(repr_)==len(keys)-1
V = [vals[i] for i in repr_]
order = sorted(range(len(V)), key=lambda j: float(V[j].real.mid()))
uncert = []
for a in range(len(V)):
    for b in range(a+1, len(V)):
        if V[a].overlaps(V[b]): uncert.append((repr_[a], repr_[b]))
print("class-representative pairs NOT numerically separated at prec", prec, ":", len(uncert), uncert[:10])
# candidate 57: Re(E57) vs everyone else
others_min = min(Enum[i].real.lower() for i in range(len(cands)) if i!=57)
print("max Re(E57) upper bound:", Enum[57].real.upper().str(5), " min Re(E_j), j!=57:", others_min.str(10),
      " separated:", Enum[57].real.upper() < others_min)
json.dump(dict(prec=prec, counts=counts, uncertified_pairs=uncert, min_margin=ms[:20]), open(f"certify_{prec}.json","w"), default=str)
