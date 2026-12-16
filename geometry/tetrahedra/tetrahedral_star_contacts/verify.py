#!/usr/bin/env python3
"""Exact arithmetic certificate for the star-contact bound. Standard library only."""
from fractions import Fraction as Q

def pos(label,x):
    assert x>0, (label,x)
    print(f'{label}: {x} > 0 ({float(x):.12g})')

def C(e): return 4/((1+3*e)*(2-3*e)**2)
def old_cert(X,E,G,b,target):
    assert 3<X<b<6 and X**3<32 and X**4<108
    assert 0<E<Q(1,6) and 0<G<E and G+Q(2,3)-E>0
    pos('finite-tilt ceiling at '+str(X),C(E)-(X/3)**3)
    pos('gamma ceiling at '+str(X),9*(1+3*E)*(G+Q(2,3)-E)**2-4)
    pos('old comparison at '+str(X),X*((Q(1,3)+E-2*G)*b-(3*E-2*G)*X)-target)

R=Q('3.071'); l=Q('3.069'); b=Q('4.621'); B0=Q('4.642'); B1=Q('4.6285')
alpha=Q(1,13); Hcube=432*(1-3*alpha)
H=lambda B,L:(11*B+30+3*L)/13
pos('star lower B',Hcube-H(b,R)**3)
old_cert(R,Q('0.105970'),Q('0.020023'),B0,R)
old_cert(l,Q('0.104446'),Q('0.019509'),b,R)
# Individual untilted star degrees > d; maximum opposite barycentric coordinate.
d=Q('0.7797'); M=Q('0.756')
pos('degree lower',54-(3+d)**3)
A=1+(2*(B0-3)-3*d)/3
pos('barycentric cap',M*l-(1+A))
# New affine minorant. theta is the SUM of the three retained values.
eta=Q('0.56069'); z=Q('0.9455'); c0=Q('1.764'); h=1-M*(1-z)
slope=(h-eta)/z; lam=eta+2*slope-1; c=2*slope-eta
assert 0<z<1 and 0<slope<M and c>=0 and lam>0
k=3/R
assert 1+eta-slope>0
pos('direction theta=1',2*k**3-(1+eta-slope)**3)
pos('direction theta=2',k**3*c0*(1+c0)**2-(eta+c0)**3)
pos('direction theta=2+z',k**3*z-h**3)
for X in [l,R]: pos('improved comparison at '+str(X),X*(lam*B1-c*X)-R)
# Check the finite template witness and difference-body inclusion.
from itertools import combinations, permutations, product
V = [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
U = [[(Q(0),)*3]+[tuple(-Q(v[k],10)-(v[k] if j==k else 0)
                         for k in range(3)) for j in range(3)] for v in V]
mid=lambda a,b: tuple((x+y)/2 for x,y in zip(a,b))
witness=[U[0][1],mid(U[1][2],U[1][3]),U[2][3],U[3][2]]
assert tuple(sum(w[k] for w in witness) for k in range(3)) == tuple(Q(V[0][k],4)-Q(5*V[1][k],4) for k in range(3))
assert tuple(sum(sum(u[k] for u in block)/4 for block in U) for k in range(3))==(0,0,0)
for block in U:
    for p,q in combinations(block,2):
        dvec=[abs(a-b) for a,b in zip(p,q)]
        assert max(dvec)<=Q(11,10) and sum(dvec)<=Q(11,5)
# Verify all ordered pairs of distinct vertices are in the orbit.
orbit=set()
for perm in permutations(range(3)):
    for signs in product((-1,1),repeat=3):
        if signs[0]*signs[1]*signs[2]!=1: continue
        g=lambda v:tuple(signs[k]*v[perm[k]] for k in range(3))
        assert {g(v) for v in V}==set(V)
        assert {frozenset(g(u) for u in block) for block in U}=={frozenset(block) for block in U}
        orbit.add((g(V[0]),g(V[1])))
assert len(orbit)==12
print('Template witness, group orbit, centered sum and difference-body checks passed.')

# Near-minimal stars: lower h0 on true cube root, upper Hbar on average intercept.
h0=Q('6.92649'); Hbar=H(B1,R); Delta=Hbar-h0; Hmax=h0+4*Delta; x=Hmax/h0
pos('intercept floor',Hcube-h0**3)
assert Delta>0
pos('all stars in small-deficit regime',C(Q(1,20))-x**3)
mu=(1+x+x*x)*Delta/h0
# e^2 <= 80/513*(rho-1), so averaged error is at most delta.
delta=Q('0.080')
pos('squared mean error',delta**2-(Q(11,20)*Hmax)**2*Q(80,513)*mu)
s=h0/48-delta; t=5*h0/48-delta
assert s>0 and t>0
pos('final volume contradiction',s*l+t*b-R)
print('L range:',l,R,'B range:',b,B1)
print('lambda,c:',lam,c,'Hbar:',Hbar,'Hmax:',Hmax,'mean relative excess <=',mu)
print('upper endpoint:',27/R,float(27/R))
old=Q(67500,7673); new=27/R
pos('improvement',old-new)
print('relative interval width reduction (%):',float(100*(old-new)/(old-Q(9,2))))
print('ALL EXACT CHECKS PASSED')
