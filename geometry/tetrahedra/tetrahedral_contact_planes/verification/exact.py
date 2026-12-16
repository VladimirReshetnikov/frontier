"""Small exact checks for the hand arguments and the numerical targets."""
from fractions import Fraction as Q
from itertools import permutations, combinations
from math import prod
if not __debug__:
    raise SystemExit('Enable assertions.')
R = Q(567,128)
assert R == Q('4.4296875') and 27/R == Q(128,21) < Q(619,100)
assert Q(619,100) - 27/R == Q(199,2100)
c0, c1 = Q(12599,10000), Q(63,50)
assert c0**3 < 2 < c1**3
assert Q(52,25)**3 < 9 and Q(79,50)**3 < 4
assert c0*Q(52,25)+(c0-1)*Q(79,50)>3
assert (1+Q(8,25)/8)**3 < Q(9,8)
L = (2*c0*Q(8,25)*Q(9,4)+2*(c0-1))/c1
assert L > Q(37,20) and (4*c0-5)*Q(37,20) > (c0-1)**2
print('PASS: target and scalar inequalities for symmetric matrices.')
a, b, S, H = Q(5,12), Q(7,24), Q(3077,1000), Q(177,40)
I = range(4)
P = [[0,a,b,b],[a,0,b,b],[b,b,0,a],[b,b,a,0]]
T=Q(0)
# Generate every parent assignment and discard cycles.
for root in I:
    J=[t for t in I if t!=root]
    from itertools import product
    for vals in product(*[[t for t in I if t!=j] for j in J]):
        parent=dict(zip(J,vals))
        for j in J:
            for _ in range(3):
                if j!=root: j=parent[j]
            if j!=root: break
        else:
            T+=prod(1/P[parent[j]][j] for j in J)
B=1/a+2/b
assert T == 8*(B-1/a)*(B-1/b)**2 <= 64*S**3
assert 4*a <= 1+3/S
assert 3 <= S <= H < R
f=1-2*(a*a+2*b*b)
assert f==Q(5,16)
k=Q(14,17)
assert ((1-1/(B*a))/a)/((1-1/(B*b))/b)==k
assert (B+1/a)*(k*a+b)==(B+1/b)*2*b
d3=54*a*b*b
s=(H-S*S*f)/2
assert s>0
assert (H-k*s-Q(8,10000))**3 > S**3*d3
offset=k*a*(2*b-a)+2*a*b
assert S**3*d3*k > (k*s+S**2*offset+Q(13,100))**3
print('PASS: the old inequalities allow H = 177/40.')
print('PASS: the new contact inequality fails by more than 13/100 in H units.')
