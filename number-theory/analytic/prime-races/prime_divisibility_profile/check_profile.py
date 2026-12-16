#!/usr/bin/env python3
"""Illustrate the aligned spectral profile; not a proof or search for recurrence times.
Requires mpmath.  No zero ordinates, simplicity or LI assumptions needed.
"""
import argparse
import math
import mpmath as mp


def factors(n):
    out = []
    d = 2
    while d*d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def primitive_root(q):
    fs = factors(q-1)
    return next(g for g in range(2,q) if all(pow(g,(q-1)//p,q)!=1 for p in fs))


def mangoldt(n):
    fs = factors(n)
    return mp.log(fs[0]) if len(fs)==1 else mp.mpf(0)


def profile(q):
    assert q >= 3 and factors(q) == [q] and all(q % d for d in range(2,math.isqrt(q)+1))
    g = primitive_root(q)
    m = q-1
    units = [pow(g,j,q) for j in range(m)]
    idx = {a:j for j,a in enumerate(units)}
    w = mp.exp(2j*mp.pi/m)
    # ζ(s,a/q) = 1/(s-1) - digamma(a/q) - γ_1(a/q)(s-1) + ...
    # L(s,χ) = q^{-s} Σχ(a)ζ(s,a/q); nonprincipal pole cancels.
    dig = [mp.digamma(mp.mpf(a)/q) for a in units]
    st1 = [mp.stieltjes(1,mp.mpf(a)/q) for a in units]
    C = mp.log(mp.mpf(q)/(2*mp.pi))-mp.euler
    b = [2+mp.euler-mp.log(4*mp.pi)]
    for k in range(1,m):
        chi = [w**((k*j)%m) for j in range(m)]
        L1 = -sum(c*d for c,d in zip(chi,dig))/q
        Lp1 = sum(c*(-s+mp.log(q)*d) for c,s,d in zip(chi,st1,dig))/q
        b.append(C-mp.log(2)*(-1)**k+2*mp.re(Lp1/L1))
    assert min(b)>0, 'Positive zero masses expected (numerical check only)'
    assert max(abs(b[k]-b[-k % m]) for k in range(m)) < mp.mpf('1e-25')
    V = {}
    approx = {}
    for a in units:
        v = sum(b[k]*w**((-k*idx[a])%m) for k in range(m))/m
        assert abs(mp.im(v)) < mp.mpf('1e-25')
        V[a] = mp.re(v)
        ai = pow(a,-1,q)
        approx[a] = (C if a==1 else 0)-(mp.log(2) if a==q-1 else 0)-mangoldt(a)/a-mangoldt(ai)/ai
    assert max(abs(V[a]-V[pow(a,-1,q)]) for a in units)<mp.mpf('1e-25')
    assert abs(sum(V.values())-b[0])<mp.mpf('1e-25')
    # Independently verify the character calculation at finite cutoff q².
    S = {a:mp.mpf(0) for a in units}
    for n in range(2,q*q+1):
        if n % q:
            S[n%q] += mangoldt(n)/n
    formal = []
    for k in range(m):
        Sk = sum(S[a]*w**((k*idx[a])%m) for a in units)
        formal.append(C-mp.log(2)*(-1)**k-2*mp.re(Sk))
    for a in units:
        fourier = sum(formal[k]*w**((-k*idx[a])%m) for k in range(m))/m
        direct = (C if a==1 else 0)-(mp.log(2) if a==q-1 else 0)-S[a]-S[pow(a,-1,q)]
        assert abs(fourier-direct)<mp.mpf('1e-25')
    err=max(abs(V[a]-approx[a]) for a in units)
    print(f'q={q:4d}  V(1)={float(V[1]): .8f}  C_q={float(C): .8f}  max profile error={float(err):.6g}  normalized error={float(err*q/mp.log(q)**2):.5g}')
    for n,m1 in [(1,2),(1,3),(2,3),(2,4),(2,6),(3,4),(3,9)]:
        if 2*m1>=q: continue
        val=-mp.mpf(m1)/n*V[m1*pow(n,-1,q)%q]
        truth=mangoldt(m1//n) if m1%n==0 else mp.mpf(0)
        print(f'  ({m1:2d},{n:2d}): aligned reading={float(val): .7f}  target={float(truth):.7f}')
    return V


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('q',type=int,nargs='*',default=[7,17,43])
    a=p.parse_args()
    mp.mp.dps=42
    for q in a.q: profile(q)
    print('Finite character orthogonality, conjugation symmetry, positivity and total mass checks passed.')
    print('Numerical illustration only; small moduli are not expected to satisfy asymptotic thresholds.')

if __name__=='__main__': main()
