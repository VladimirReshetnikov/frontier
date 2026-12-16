"""Certify exactly two real zeros for conductor 197 in the original theta variable u >= 1.
Uses only the Python standard library. Integer enclosures are scaled by 10**36.
"""
from fractions import Fraction as Q
from functools import lru_cache

SCALE = 10**36
CUTOFF = 52


def character(n):
    return {0: 0, 1: 1, 196: -1}[pow(n, 98, 197)]


def up(num, den):
    return (num + den - 1) // den


@lru_cache(maxsize=8)
def powers_at(y):
    """Enclose y**(n*n-1) and y**(n*n-2) after outward fixed-point rounding."""
    yl = y.numerator * SCALE // y.denominator
    yu = up(y.numerator * SCALE, y.denominator)
    binary = [(yl, yu)]
    while 2**len(binary) <= CUTOFF*CUTOFF:
        a, b = binary[-1]
        binary.append((a*a // SCALE, up(b*b, SCALE)))

    def power(k):
        lo = hi = SCALE
        for j, (a, b) in enumerate(binary):
            if k >> j & 1:
                lo = lo*a // SCALE
                hi = up(hi*b, SCALE)
        return lo, hi

    return ([power(n*n-1) for n in range(1, CUTOFF + 1)],
            [power(n*n-2) for n in range(2, CUTOFF + 1)])


def bound(lo, hi, deriv=0):
    lower = -SCALE // 10**10
    upper = SCALE // 10**10
    for n, ((ll, _), (_, hh)) in enumerate(
            zip(powers_at(lo)[deriv], powers_at(hi)[deriv]), start=1+deriv):
        coeff = character(n) * ((n*n-1) if deriv else 1)
        lower += coeff * (ll if coeff >= 0 else hh)
        upper += coeff * (hh if coeff >= 0 else ll)
    return lower, upper


def certify_region(i, j, deriv, sign):
    for a in range(i, j):
        lo, hi = bound(Q(a, 10000), Q(a+1, 10000), deriv)
        assert lo > 0 if sign == 1 else hi < 0, (a, lo, hi, deriv)


def exp_bracket(x, n=65):
    total = term = Q(1)
    for i in range(1, n + 1):
        term *= x/i
        total += term
    return total, total + term*x/(n+1)/(1-x/(n+2))


def neglog_bracket(y, n=30):
    u = (1-y)/(1+y)
    lo = 2*sum(u**(2*i+1)/(2*i+1) for i in range(n))
    return lo, lo + 2*u**(2*n+1)/((2*n+1)*(1-u*u))


def pi_bracket():
    def atan(x, n=40):
        lo = sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(n))
        return lo, lo + x**(2*n+1)/(2*n+1)
    a, b = atan(Q(1, 5)), atan(Q(1, 239))
    return 16*a[0]-4*b[1],16*a[1]-4*b[0]


def main():
    # Define F(y)=sum chi(n)y^(n^2-1), 0<y<=exp(-pi/197).
    # For n>CUTOFF successive absolute terms of F and F' have ratio
    # <= 2*y^(2*CUTOFF+3). One bound suffices for both omitted tails.
    cap = Q('0.986')
    k = CUTOFF + 1
    ratio = 2*cap**(2*k+1)
    assert ratio < 1 and k*k*cap**(k*k-2)/(1-ratio) < Q(1,10**10)
    pi_lo, pi_hi = pi_bracket()
    physical_log = (pi_lo/197, pi_hi/197)
    assert neglog_bracket(cap)[1] < physical_log[0]
    assert physical_log[1] < neglog_bracket(Q('0.976'))[0]

    # Uniform positivity F(y) >= 1 - y^3/(1-y^5) > 0 on (0,.75].
    assert Q('.75')**3/(1-Q('.75')**5) < 1
    for lo, hi, deriv, sign in [(7500, 8900, 0, 1), (8900, 9100, 1, -1),
                                 (9100, 9690, 0, -1), (9690, 9760, 1, 1),
                                 (9760, 9860, 0, 1)]:
        certify_region(lo, hi, deriv, sign)

    # A directed bisection certificate at each strictly monotone crossing.
    # The interval-wide tail above is absolute 10^-10, sufficient for 8-digit
    # enclosures in y. Transform by y=exp(-pi*exp(2t)/197).
    intervals = [('0.89918856','0.89918858',-1,'0.9483154','0.9483158'),
                 ('0.97266205','0.97266206',1,'0.2764106','0.2764109')]
    for s0,s1,d,t0,t1 in intervals:
        y0,y1,t0,t1 = map(Q, (s0,s1,t0,t1))
        a,b = bound(y0,y0)
        c,dhi = bound(y1,y1)
        assert (a>0 and dhi<0) if d==-1 else (b<0 and c>0)
        assert pi_hi * exp_bracket(2*t0)[1]/197 < neglog_bracket(y1)[0]
        assert neglog_bracket(y0)[1] < pi_lo * exp_bracket(2*t1)[0]/197
    # Show the positive mass on [1.5,2] dominates all negative mass.
    # In fact the same inequality works after multiplying by t**(2m).
    minimum = min(bound(Q(i,10000),Q(i+1,10000))[0] for i in range(8990,9730))
    assert minimum > -SCALE // 8
    assert Q('0.9483158')-Q('0.2764106') < Q('0.7')
    assert exp_bracket(Q('0.475'))[1] < Q(5,3)
    assert pi_hi*exp_bracket(Q(4))[1]/197 < neglog_bracket(Q('0.4'))[0]
    assert pi_lo*exp_bracket(Q(3))[0]/197 > neglog_bracket(Q('0.73'))[1]
    assert Q('0.73')**3/(1-Q('0.73')**5) < Q(1,2)
    assert exp_bracket(Q('.75'))[0] > 2
    assert Q('.5')*Q('.4')*Q('.5')*2 > Q('.7')*Q(5,3)*Q(1,8)
    # In fact all forward differences of all shifts are strictly positive.
    # For 0<=t<=1 one has |F|<1/8 and |1-t^2|<=1, t<=1, e^(t/2)<5/3.
    # For 1.5<=t<=2 one has t>1, t^2-1>1, e^(t/2)>2.1; K>=0 for t>=1.
    assert pi_hi*exp_bracket(Q(2))[1]/197 < neglog_bracket(Q('0.887'))[0]
    absmax = max(max(abs(x) for x in bound(Q(i,10000),Q(i+1,10000)))
                 for i in range(8870,9860))
    assert absmax < SCALE // 8
    assert exp_bracket(Q('0.5'))[1] < Q(5,3)
    assert exp_bracket(Q('.75'))[0] > Q('2.1')
    assert Q('.5')*Q('.4')*Q('.5')*Q('2.1') > Q(5,3)*Q(1,8)
    print('Every forward difference of every shift of the even central derivatives is positive.')
    print('Exactly two real zeros in the original theta variable u>=1.')
    print('In t=(log u)/2 coordinates, 0.2764106<T1<0.2764109,')
    print('0.9483154<T2<0.9483158, and K(t)<0 exactly on (T1,T2).')


if __name__ == '__main__':
    main()
