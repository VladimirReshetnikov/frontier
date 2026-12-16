"""Integer certificate for 3.84 <= A <= 3.87. Run with Python 3.9+."""
from itertools import product
from functools import lru_cache
if not __debug__: raise RuntimeError("Run without -O")
def rows(i):
    for a in product([0,1,2], repeat=3):
        s = 1 if sum(a)>4 else -1
        z = a[:i]+(0,)+a[i:]
        yield tuple(s*int(x==2) for x in z)+tuple(s*int(x==1) for x in z)+(s,)
def choices():
    C = {(0,)*9}
    for i in range(4):
        C = {tuple(u+v for u,v in zip(x,y)) for x in C for y in rows(i)}
    return {tuple(sorted(zip(c[:4],c[4:8])))+(c[8],) for c in C}
# A,mu,slopes in 1/S, scalar minima in 1/S^2.
S=10000
step=20
def root(x):
    z=int(x**(1/3))
    while z**3>x: z-=1
    while (z+1)**3<=x: z+=1
    assert 0<=z and z**3<=x<(z+1)**3
    return z
@lru_cache(None)
def points(V):
    assert V>3*S
    return [root(27*x*x*(V-x)*S**3)//2+x*x//2 for x in range(S,3*S+1,step)]
@lru_cache(None)
def price(A,b,c,lo=S,hi=24000):
    # min f_A(a,t)+b*a+c*t on [lo/S,hi/S] x R_+. b and c scaled.
    P=points(A+2*c)
    # convex quadratic x^2/2 falls below chord by at most step^2/8.
    return min(y+b*(S+i*step) for i,y in enumerate(P) if lo<=S+i*step<=hi)-(step*step+7)//8
T=540010000
def bound(A, mu, g, data, z=0):
    return mu*(A+3*S)-(3*S+z*g)*A+sum(price(A,g*(x+y)-mu,-g*y) for x,y in data)
def verify():
    C=choices()
    assert len(C)==2253
    # special rows first: d<=0.59, t<=.4a
    for A in [38400,38700]:
        mu=23560
        h=mu*(A+3*S)-3*S*A+3*price(A,-mu,0,S,3*S)+price(A,-mu,0,24000,3*S)
        print(A,"large width",h)
        assert h>=T
        for mu,b,c,v in [(23820,2800,-2800,-2800*5900),(23630,-1760,4400,0)]:
            h=mu*(A+3*S)-3*S*A+3*price(A,-mu,0)+price(A,b-mu,c)+v
            print(A,b,c,h)
            assert h>=T
    worst=1000*S*S
    for q in sorted(C):
        for mu in [23600,23500,23700,23400,23800,23300,23900,23200,24000,23100,24100,23000,24200,22900,24300]:
            v=min(bound(A,mu,365,q[:4],q[4]) for A in (38400,38700))
            if v>=T:
                worst=min(worst,v)
                break
        else: raise AssertionError(q)
    print("PASS",len(C),"patterns. Minimum accepted bound times 10^8 =",worst)
if __name__=="__main__": verify()
