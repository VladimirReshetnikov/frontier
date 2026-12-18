"""Unconditional separation at level N: formal merges are exact identities (upper bound);
here every pair of class representatives is separated by direct Arb enclosures of either
the value v or log|v| = Re(E), E = b*Log(a).  Classes whose key contains an unknown branch
integer are reported separately."""
import sys, time; sys.set_int_max_str_digits(0)
from flint import acb, arb, ctx
from param_engine import run
N = int(sys.argv[1]); prec = int(sys.argv[2])
t0 = time.time()
eng, levels, reps, counts, cbl, logs = run(N, 800, verbose=False)
ctx.prec = prec
def parse(s):
    d=0
    for p,ch in enumerate(s[1:-1],1):
        if ch=="(": d+=1
        elif ch==")": d-=1
        elif ch=="^" and d==0: return s[1:p], s[p+1:-1]
cache={"i": acb(0,1)}
def xexp(E):
    """exp with the reduction of Im E mod 2*pi done explicitly (arb gives up for huge Im E)."""
    v = E.exp()
    if v.is_finite() or not E.imag.is_finite() or not E.real.is_finite():
        return v
    try:
        k = arb(E.imag / (2*arb.pi())).floor().unique_fmpz()
    except Exception:
        return v
    th = E.imag - 2*arb.pi()*arb(k)
    return E.real.exp() * acb(th.cos(), th.sin())
def val(s):
    if s not in cache:
        A,B=parse(s); cache[s]=xexp(val(B)*val(A).log())
    return cache[s]
reprs=[]; special=[]
for j,(key,s) in enumerate(zip(levels[N], reps[N])):
    if any(x<0 for x,_ in key[1]): special.append(j); continue
    A,B=parse(s); E=val(B)*val(A).log(); v=xexp(E); reprs.append((j,E,v))
print("classes", len(levels[N]), "with unknown branch integer:", special, [reps[N][j][:100] for j in special])
# sweep on Re E
iv=[]
for j,E,v in reprs:
    r=E.real
    lo = r.lower() if r.is_finite() else arb("-inf"); hi = r.upper() if r.is_finite() else arb("inf")
    iv.append((float(lo) if lo.is_finite() else -float('inf'), j, E, v, lo, hi))
iv.sort(key=lambda t: t[0])
active=[]; uns=[]; checked=0
for lo_f, j, E, v, lo, hi in iv:
    active=[a for a in active if not (a[5] < lo)]
    for a in active:
        checked+=1
        if v.overlaps(a[3]) and E.real.overlaps(a[2].real):
            uns.append((a[1], j))
    active.append((lo_f, j, E, v, lo, hi))
print("pairs with overlapping log-modulus:", checked, "unseparated:", len(uns))
from collections import Counter
c=Counter(x for p in uns for x in p)
for j,k in c.most_common(12): print("  ", j, k, reps[N][j][:90])
print(uns[:20]); print(f"t={time.time()-t0:.0f}s")
wide={j for j,k in c.items() if k>50}
rest=[p for p in uns if p[0] not in wide and p[1] not in wide]
print("wide representatives:", sorted(wide), "unseparated pairs avoiding them:", len(rest), rest[:10])
lower = len(levels[N]) - len(special) - len(wide) - len({x for p in rest for x in p})//1
print("unconditional bounds:", len(levels[N]) - len(special) - len(wide) - (len(rest) and 1), "<= a(N) <=", len(levels[N]), "(rest pairs must be resolved for the lower bound as stated)")
