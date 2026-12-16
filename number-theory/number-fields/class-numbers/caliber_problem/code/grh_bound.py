"""Explicit GRH lower bound for L(1,chi) for a real primitive EVEN character of conductor q
(Theorem G of the paper), and the resulting threshold B(M) for the caliber problem.

  log L(1,chi) >= S - E,   E = ( t0 + (lam*A1 + A2/4)/delta + Q ) / (1-kappa1),
  lam = (1/2) log(q/pi),
  W(n) = 1 (n<=Y), (log(X+)-log n)/(2 delta) (Y<=n<=X+), 0 (n>=X+),  Y=X e^-delta, X+=X e^delta,
  S    = sum_{n=p^k} chi(n) Lambda(n) W(n) / (n log n)  >=  Smin = sum_p sum_k (-1)^k W(p^k)/(k p^k),
  Q    = (1/delta) sum_n Lambda(n) W(n)/n * ( Y^-1/2/log(nY) + X+^-1/2/log(n X+) ),
  A1   = Y^-1/2/log Y + X+^-1/2/log X+,   A2 = Y^-1/2/log^2 Y + X+^-1/2/log^2 X+,
  t0   = Y^-1 / (2 delta (1-Y^-2) log Y),
  kappa1 = 2 cosh(delta/2) / (delta sqrt X).
"""
import math, sys
import mpmath as mp

def primes_upto(n):
    s = bytearray([1])*(n+1); s[0:2] = b"\0\0"
    for i in range(2, int(n**0.5)+1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]

def constants(X, delta, dps=30):
    mp.mp.dps = dps
    X = mp.mpf(X); delta = mp.mpf(delta)
    U = mp.log(X); Y = X*mp.exp(-delta); Xp = X*mp.exp(delta)
    assert Y > 1
    LY, LX = mp.log(Y), mp.log(Xp)
    def W(n):
        ln = mp.log(n)
        if ln <= LY: return mp.mpf(1)
        if ln >= LX: return mp.mpf(0)
        return (LX - ln)/(2*delta)
    Smin = mp.mpf(0); Q = mp.mpf(0); Splus = mp.mpf(0)
    ys, xs = Y**mp.mpf(-0.5), Xp**mp.mpf(-0.5)
    for p in primes_upto(int(mp.floor(Xp))):
        lp = mp.log(p); pk = p; k = 1
        while pk < Xp:
            w = W(pk)
            Smin += (-1)**k * w/(k*pk)
            Splus += w/(k*pk)
            Q += lp*w/pk*(ys/(mp.log(pk)+LY) + xs/(mp.log(pk)+LX))
            pk *= p; k += 1
    Q /= delta
    A1 = ys/LY + xs/LX
    A2 = ys/LY**2 + xs/LX**2
    t0 = (1/Y)/(2*delta*(1-Y**-2)*LY)
    kappa1 = 2*mp.cosh(delta/2)/(delta*mp.sqrt(X))
    assert kappa1 < 1
    return dict(X=X, delta=delta, Y=Y, Xp=Xp, Smin=Smin, Splus=Splus, Q=Q, A1=A1, A2=A2, t0=t0, kappa1=kappa1)

def E_of(c, q):
    lam = mp.log(mp.mpf(q)/mp.pi)/2
    return (c['t0'] + (lam*c['A1'] + c['A2']/4)/c['delta'] + c['Q'])/(1-c['kappa1'])

def Lmin(c, q):
    return mp.exp(c['Smin'] - E_of(c, q))

# ---- the sequence s_j (each a>=1 repeated 2^omega(a) times) and Lambda(M) = sum_{j<=M} log s_j
def Lam(M):
    mp.mp.dps = 30
    tot = mp.mpf(0); j = 0; a = 0
    while j < M:
        a += 1
        n = a; w = 0; p = 2
        while p*p <= n:
            if n % p == 0:
                w += 1
                while n % p == 0: n //= p
            p += 1
        if n > 1: w += 1
        take = min(2**w, M-j)
        tot += take*mp.log(a); j += take
    return tot, a

def margin(c, M, D):
    """F(D) = sqrt(D)*Lmin(D) - (M log D - 2 Lambda(M));  kappa(D)<=M forces F(D)<0."""
    lamM, sM = Lam(M)
    return mp.sqrt(D)*Lmin(c, D) - (M*mp.log(D) - 2*lamM)

if __name__ == "__main__":
    M = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    lamM, sM = Lam(M)
    print("M=%d  s_M=%d  Lambda(M)=%s" % (M, sM, mp.nstr(lamM, 12)))
    best = None
    for X in (400, 600, 800, 1000, 1500, 2000, 3000, 5000, 8000, 12000, 20000):
        for delta in (0.5, 0.75, 1.0, 1.5, 2.0, 2.5):
            c = constants(X, delta, dps=20)
            # smallest D (on a geometric grid) with positive margin
            lo, hi = 1e6, 1e12
            if margin(c, M, hi) <= 0: continue
            for _ in range(60):
                mid = math.sqrt(lo*hi)
                if margin(c, M, mid) > 0: hi = mid
                else: lo = mid
            if best is None or hi < best[0]: best = (hi, X, delta)
    print("best threshold  B ~ %.4g  at X=%g delta=%g" % best)
    c = constants(best[1], best[2])
    for k in ('Smin','Q','A1','A2','t0','kappa1'):
        print("  %-7s = %s" % (k, mp.nstr(c[k], 15)))
    print("  Lmin at B: ", mp.nstr(Lmin(c, best[0]), 8), "  E at B:", mp.nstr(E_of(c,best[0]),8))
