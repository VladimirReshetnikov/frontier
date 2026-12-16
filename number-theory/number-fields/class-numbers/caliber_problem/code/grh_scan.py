import math, sys, mpmath as mp
from grh_bound import constants, margin, Lam, Lmin, E_of
M = int(sys.argv[1])
best=None
for X in (60,80,100,150,200,300,400,600,900):
    for delta in (1.5,2.0,2.5,3.0,3.5,4.0):
        if X*math.exp(-delta) <= 2.5: continue
        c = constants(X, delta, dps=20)
        lo, hi = 1e6, 1e12
        if margin(c, M, hi) <= 0: continue
        for _ in range(50):
            mid = math.sqrt(lo*hi)
            if margin(c, M, mid) > 0: hi = mid
            else: lo = mid
        if best is None or hi < best[0]: best=(hi,X,delta)
        print("X=%5g delta=%3g  Y=%7.2f X+=%9.1f  B=%.4g" % (X,delta,X*math.exp(-delta),X*math.exp(delta),hi))
print("BEST", best)
