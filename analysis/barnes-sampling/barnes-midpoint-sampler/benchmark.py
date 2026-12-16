"""CPython Fraction timings for exact evaluation followed by 129-bit-grid rounding."""
import platform
from functools import lru_cache
from statistics import median
from time import perf_counter
from barnes import Q, sample
from dyadic_baseline import sample as baseline
import dyadic_baseline as dy
from math import comb

@lru_cache(None)
def endpoints_for_panel(B,K):
    power=dy.sums(B,K)
    C = [Q(sum(comb(k,j)*2**j*(-B+1)**(k-j)*power[j]
             for j in range(k+1)),2**k) for k in range(K+1)]
    h=Q(B-1,2)
    return [2*(-1)**k*comb(k+2,2)*((B+h)*C[k]+C[k+1])
            for k in range(K)]

def dyadic_horner(x):
    total=Q(0)
    for j in range(26):
        B=2**j
        h=Q(B-1,2)
        v=1/(B-1+h+x)
        m=Q(0)
        for c in reversed(endpoints_for_panel(B,95)):
            m=m*v+c
        total+=m*v**3
    return total+dy.tail(2**26-2+x+Q(1,2),x)

def rounded(f,x):
    s=2**129
    return Q(round(f(x)*s),s)

if __name__=='__main__':
    print(platform.python_implementation(),platform.python_version(),platform.machine())
    xs=list(map(Q,['1','11/10','7/3','1005/7','1000',
                   str(Q(2**128+1,2**128-1)),str(Q(3**81+7,2**128-1))]))
    for x in xs:
        b=baseline(x)
        assert b==dyadic_horner(x)
        assert abs(sample(x)-rounded(dyadic_horner,x))<=Q(1,2**128)
        def ms(f):
            times=[]
            f(x)
            for _ in range(9):
                t=perf_counter(); f(x); times.append(1e3*(perf_counter()-t))
            return median(times)
        a=ms(sample)
        h=ms(lambda x: rounded(dyadic_horner,x))
        print(f'{x.numerator.bit_length():3d}/{x.denominator.bit_length():3d} bits: midpoint {a:.3f} ms; cached dyadic {h:.3f} ms; ratio {h/a:.0f}x')
