"""n = 13: exact merges from the formal run (symbolic branch for the one uncertifiable log),
direct Arb separation for all other class representatives."""
import sys, time
sys.set_int_max_str_digits(0)
from collections import defaultdict
from flint import acb, ctx
from schanuel_a198683 import run
prec = int(sys.argv[1])
eng, levels, reps, counts, cands, logs = run(13, 800, verbose=False, symbolic_m=True)
ctx.prec = prec
def parse(s):
    depth=0
    for p,ch in enumerate(s[1:-1],1):
        if ch=="(": depth+=1
        elif ch==")": depth-=1
        elif ch=="^" and depth==0: return s[1:p], s[p+1:-1]
cache={"i": acb(0,1)}; cut=[]
def logp(a, lab):
    if not (a.imag > 0 or a.imag < 0 or a.real > 0): cut.append(lab)
    return a.log()
def val(s):
    if s not in cache:
        A,B=parse(s); cache[s]=(val(B)*logp(val(A),A)).exp()
    return cache[s]
lvl={n:[val(r) for r in reps[n]] for n in range(1,13)}
cut.clear()
cls=defaultdict(list)
for i,c in enumerate(cands): cls[c['key']].append(i)
sym=[i for i,c in enumerate(cands) if c['key'][0]=="SYMBOLIC"]
reprs=[m[0] for m in cls.values() if m[0] not in sym]
V={}
for i in reprs:
    c=cands[i]; a=lvl[c['k']][c['ia']]; b=lvl[13-c['k']][c['ib']]
    V[i]=(b*logp(a,(c['k'],c['ia']))).exp()
print("classes", len(cls), "symbolic", sym, "logs touching the cut (direct):", cut[:5], len(cut))
items=sorted(reprs, key=lambda i: float(V[i].real.mid()))
uns=[]
for x in range(len(reprs)):
    for y in range(x+1,len(reprs)):
        if V[reprs[x]].overlaps(V[reprs[y]]): uns.append((reprs[x],reprs[y]))
print("unseparated representative pairs:", len(uns), uns[:10])
for i in sym:
    c=cands[i]; print("symbolic candidate", i, (c['k'],c['ia'],c['ib']), reps[12][c['ia']][:80])
from collections import Counter
cnt=Counter(); 
for a,b in uns: cnt[a]+=1; cnt[b]+=1
wide=[i for i,k in cnt.items() if k>50]
print("representatives with wide balls:", len(wide), [(i,(cands[i]['k'],cands[i]['ia'],cands[i]['ib'])) for i in wide][:12])
rest=[(a,b) for a,b in uns if a not in wide and b not in wide]
print("unseparated pairs not involving a wide ball:", len(rest), rest[:10])
