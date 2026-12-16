"""Independent Legendre-function and rational/CRT checks, no dependencies."""
from fractions import Fraction
from itertools import product
import re
from pathlib import Path

def weight(p, r, n):
    result = r * n
    while n:
        n //= p
        result -= n
    return result

def densities(p, r, A=70):
    period = 3 if p == 7 else 12
    phases = {pow(2, k, p): k % 3 for k in range(period)}
    accum = [Fraction(0)] * 3
    seen = {}
    for a in range(1, A + 1):
        q = p**a
        cap = max(-1, (a-r)*(p-1)//(r*(p-1)-1))
        radius = max((i for i in range(cap+1) if weight(p,r,i) <= a-r), default=-1)
        candidates = {j * pow(s, -1, q) % q
                      for j in range(-radius, radius+1) for s in (1,2,3)}
        fresh = {x for x in candidates if x % p in phases and
                 not any(x % Q in S for Q, S in seen.items())}
        seen[q] = fresh
        for x in fresh:
            accum[phases[x % p]] += Fraction(3, period * p**(a-1))
    # Sum 3(4a+1)/[(period/3)*p**(a-1)] exactly beyond A.
    tail = Fraction(9, period*p**A) * (
        Fraction((4*A+5)*p,p-1) + Fraction(4*p,(p-1)**2))
    return accum, tail

def scaled_floor(x, places=25):
    return x.numerator*10**places // x.denominator

reference = dict(((int(a),int(b)),int(d.replace(".",""))) for a,b,d in re.findall(
    r"^density (\d+) (\d+) ([\d.]+)$",
    Path("replay-results.txt").read_text(), re.M))
data = {(p,r): densities(p,r) for p,r in product((7,13),range(1,5))}
for r,s in product(range(1,5), repeat=2):
    x, dx = data[7,r]
    y, dy = data[13,s]
    lower = 1-sum((a+dx)*(b+dy) for a,b in zip(x,y))/3
    upper = 1-sum(a*b for a,b in zip(x,y))/3
    assert scaled_floor(lower) == scaled_floor(upper) == reference[r,s]
print("16 independent rational enclosures agree at 25 decimal places.")

def first_bands(p, r):
    q = p**(2*r)
    order = (3 if p == 7 else 12)*p**(2*r-1)
    residues = {sig*pow(s,-1,q)%q for sig in (-1,1) for s in (1,2,3)}
    logs, z = [], 1
    for k in range(order):
        if z in residues:
            logs.append(k)
        z = 2*z%q
    assert z == 1
    return order, logs

m, us = first_bands(7,2)
n, vs = first_bands(13,2)
crt = sorted(x+m*((y-x)//3 * pow(m//3,-1,n//3)%(n//3))
             for x,y in product(us,vs) if (y-x)%3 == 0)
assert len(crt) == 6 and crt[0] == 0 and crt[1] == 3688964
assert (2*pow(2,crt[1],7**5)%7**5,3*pow(2,crt[1],13**5)%13**5)==(2402,28562)
print("Independent first-layer CRT and two residues certify the first joint witness.")

for r,s in product(range(1,11),repeat=2):
    k = 6*7**(2*r-1)*13**(2*s-1)
    assert pow(2,k,7**(2*r)) == 1 and pow(2,k,13**(2*s)) == 13**(2*s)-1
print("100 half-period witness pairs independently checked.")
