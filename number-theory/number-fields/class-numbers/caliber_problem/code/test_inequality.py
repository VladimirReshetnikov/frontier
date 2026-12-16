"""Numerical test of Theorem G (the explicit GRH inequality) against true values of L(1,chi_D).

True value:  L(1,chi_D) = (2/sqrt D) * sum_{reduced forms} log(omega)     (class number formula + cycle identity),
computed from the exact list of reduced forms.  Bound:  exp(S_chi - E(D)).
The bound must never exceed the true value; with a long sum (large X) it should come close to it.
"""
import math, sys, random
import mpmath as mp
sys.path.insert(0,'.')
from ref_small import reduced_by_lemma, is_fund, kron
from grh_bound import constants, E_of, primes_upto

def S_chi(c, D):
    Xp, Y, delta = c['Xp'], c['Y'], c['delta']
    LY, LX = mp.log(Y), mp.log(Xp)
    S = mp.mpf(0)
    for p in primes_upto(int(mp.floor(Xp))):
        e = kron(D, p)
        if e == 0: continue
        pk = p; k = 1
        while pk < Xp:
            ln = mp.log(pk)
            w = 1 if ln <= LY else (LX-ln)/(2*delta)
            S += (e**k)*w/(k*pk)
            pk *= p; k += 1
    return S

def forms_fast(D):
    """reduced forms via Lemma 1, divisors found by trial up to sqrt(m)."""
    out = []; r = math.isqrt(D)
    for b in range(1, r+1):
        if (b-D) % 2 or (D-b*b) % 4: continue
        m = (D-b*b)//4
        if m <= 0: continue
        a = 1
        while a*a <= m:
            if m % a == 0:
                c = m//a
                if c - a < b:
                    out.append((a,b,-c))
                    if c != a: out.append((c,b,-a))
            a += 1
    return out

def L_true(D):
    s = mp.mpf(0); sq = mp.sqrt(D)
    for a,b,c in forms_fast(D):
        s += mp.log((b+sq)/(2*a))
    return 2*s/sq

if __name__ == "__main__":
    mp.mp.dps = 18
    random.seed(7)
    Ds = [D for D in range(5, 3000) if is_fund(D)]
    assert all(sorted(forms_fast(D))==reduced_by_lemma(D) for D in Ds[:300])
    Ds += [D for D in random.sample(range(3000, 300000), 700) if is_fund(D)]
    for (X,delta) in ((500,2.0),(4000,1.0),(30000,0.5)):
        c = constants(X, delta, dps=25)
        worst = None; n = 0; viol = 0; ratios = []
        for D in Ds:
            if D < 8: continue
            Lt = L_true(D); Lb = mp.exp(S_chi(c, D) - E_of(c, D))
            r = Lb/Lt; ratios.append(float(r)); n += 1
            if r >= 1: viol += 1; print("VIOLATION", D, Lt, Lb)
            if worst is None or r > worst[0]: worst = (r, D)
        ratios.sort()
        print("X=%g delta=%g: %d discriminants, violations=%d, max bound/true=%.5f (D=%d), median=%.4f, min=%.4f" %
              (X, delta, n, viol, float(worst[0]), worst[1], ratios[len(ratios)//2], ratios[0]))
