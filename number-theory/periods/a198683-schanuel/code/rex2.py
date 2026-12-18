"""Certify |Re X| > 2 for X = exp(E) with E huge: reduce Im E mod 2*pi by hand."""
import sys, time; sys.set_int_max_str_digits(0)
from flint import acb, arb, ctx, fmpz
def parse(s):
    d=0
    for p,ch in enumerate(s[1:-1],1):
        if ch=="(": d+=1
        elif ch==")": d-=1
        elif ch=="^" and d==0: return s[1:p], s[p+1:-1]
def certify(s, prec):
    ctx.prec = prec
    cache={"i": acb(0,1)}
    def val(s):
        if s not in cache:
            A,B=parse(s); cache[s]=(val(B)*val(A).log()).exp()
        return cache[s]
    A,B = parse(s)
    E = val(B)*val(A).log()          # X = exp(E)
    q = E.imag / (2*arb.pi())
    k = q.floor()
    try:
        kk = k.unique_fmpz()
    except Exception:
        return E, None, None
    th = E.imag - 2*arb.pi()*arb(kk)
    c = th.cos()
    ok = (not c.contains(0)) and bool(E.real + abs(c).log() > arb(2).log())   # |Re X| = e^{Re E}|cos Im E| > 2
    return E, c, ok
if __name__ == "__main__":
    for s, prec in [(sys.argv[i], int(sys.argv[i+1])) for i in range(1, len(sys.argv), 2)]:
        t0=time.time(); E,c,ok = certify(s, prec)
        print(s, prec, "ReE", E.real.str(5)[:40], "cos(ImE)", None if c is None else c.str(6), "certified |Re X|>2:", ok, f"{time.time()-t0:.1f}s")
