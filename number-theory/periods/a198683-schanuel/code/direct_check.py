"""Independent check: evaluate every tower directly with Arb principal powers
(exp(b*log a)), without the formal ring, and certify
  (1) every direct ball overlaps the formal ball of the same candidate,
  (2) the 2926 class representatives are pairwise separated,
  (3) no principal log is taken of a ball meeting the branch cut."""
import sys, time
sys.set_int_max_str_digits(0)
from flint import acb, arb, ctx
from schanuel_a198683 import run
prec = int(sys.argv[1])
eng, levels, reps, counts, cands, logs = run(12, prec, verbose=False)
ctx.prec = prec
# rebuild (k, ia, ib) structure of each level's representatives
struct = {1: [None]}
# re-run the DP order to recover which candidate created each representative
from schanuel_a198683 import Engine
# reps strings encode the structure; parse via the run order instead:
def rep_structure(nmax=11):
    out = {1:[None]}
    for n in range(2, nmax+1):
        seen=set(); lst=[]
        for k in range(1,n):
            for ia in range(len(levels[k])):
                for ib in range(len(levels[n-k])):
                    pass
        out[n]=lst
    return out
# simpler: parse representative expression strings
def parse(s):
    if s == "i": return acb(0,1)
    assert s[0]=="(" and s[-1]==")"
    depth=0
    for p,ch in enumerate(s[1:-1],1):
        if ch=="(": depth+=1
        elif ch==")": depth-=1
        elif ch=="^" and depth==0:
            return s[1:p], s[p+1:-1]
    raise ValueError(s)
cache={"i": acb(0,1)}
cut_bad=[]
def logp(a, label):
    # certify the ball avoids the closed negative real axis, or is exactly -1
    if not (a.imag > 0 or a.imag < 0 or a.real > 0):
        if not (a.imag == 0 and a.real < 0):
            cut_bad.append(label)
    return a.log()
def val(s):
    if s in cache: return cache[s]
    A,B = parse(s)
    v = (val(B)*logp(val(A), A)).exp()
    cache[s]=v
    return v
t0=time.time()
lvl = {n:[val(r) for r in reps[n]] for n in range(1,12)}
direct=[]; Edirect=[]
for c in cands:
    a = lvl[c['k']][c['ia']]; b = lvl[12-c['k']][c['ib']]
    E = b*logp(a, (c['k'],c['ia']))
    Edirect.append(E)
print("prec", prec, "direct eval time", round(time.time()-t0,1), "branch-cut violations:", cut_bad)
mism=[i for i,c in enumerate(cands) if i!=57 and not Edirect[i].exp().overlaps(eng.ring_num(c['E']).exp())]
print("direct vs formal value mismatches:", mism[:10], len(mism))
print("E57 direct overlaps formal:", Edirect[57].overlaps(eng.ring_num(cands[57]['E'])))
from collections import defaultdict
cls=defaultdict(list)
for i,c in enumerate(cands): cls[c['key']].append(i)
reprs=[m[0] for m in cls.values() if m[0]!=57]
V=[Edirect[i].exp() for i in reprs]
unsep=[(reprs[a],reprs[b]) for a in range(len(V)) for b in range(a+1,len(V)) if V[a].overlaps(V[b])]
print("representatives:", len(reprs)+1, " unseparated pairs (direct):", len(unsep), unsep[:5])
mn=min(Edirect[i].real.lower() for i in range(len(cands)) if i!=57)
print("Re E57 upper", Edirect[57].real.upper().str(5), "< min others", mn.str(8), ":", Edirect[57].real.upper() < mn)
# merged pairs: direct balls must overlap (consistency) and how tight
rad=max(float((Edirect[m[j]].exp()-Edirect[m[0]].exp()).mid().abs_upper()) for m in cls.values() if len(m)>1 for j in range(1,len(m)) if 57 not in m)
print("max |difference of midpoints| within formal classes:", rad)
# levels n <= 11: certify pairwise separation of representatives directly
for n in range(2, 12):
    Vn = lvl[n]
    uns = sum(1 for a in range(len(Vn)) for b in range(a+1, len(Vn)) if Vn[a].overlaps(Vn[b]))
    print(f"level {n}: {len(Vn)} representatives, unseparated pairs: {uns}")
