#!/usr/bin/env python3
"""Exact limitation of the grouping and weighted star inequalities."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import prod
from replay import TREES

if not __debug__:
    raise SystemExit('Run with assertions enabled.')
I = range(4)
E = list(combinations(I,2))
a,b,c = (Q(k,100000) for k in (126974,96173,84773))
G = [[0,a,b,c],[a,0,c,b],[c,b,0,a],[b,c,a,0]]
S = a+b+c
F = S*S-sum(G[i][j]*G[j][i] for i,j in E)
H = Q(8749,2000)
s = (H-F)/2
assert s>0 and all(sum(r)==S for r in G) and 3<=S<=H and 4*a<3+S
cycle = (2,3,1,0)
for i,j in E:
    k,l = cycle[i],cycle[j]
    assert (G[i][j],G[j][i]) == (G[k][l],G[l][k])
    assert (i//2==j//2) == (k//2==l//2)
tree = sum(1/prod(G[i][j] for i,j in t) for t in TREES)
print('S, F, H, s, tree:', S,F,H,s,tree)
assert Q(639993,10000)<tree<Q(639994,10000)


def wedge(T):
    # T[e][k] is the fraction of edge e in group k.
    U = [[Q(0)]*4 for _ in range(3)]
    for e,(i,j) in enumerate(E):
        for k in range(3):
            U[k][i] += T[e][k]*G[i][j]
            U[k][j] += T[e][k]*G[j][i]
    x,y,z = [[u-v[-1] for u in v[:3]] for v in U]
    return sum(x[i]*(y[i-2]*z[i-1]-y[i-1]*z[i-2]) for i in range(3))


def partition(k):
    return [[int(i==j) for i in I] for j in k]


def check_cubic(f):
    # Interpolate in the Bernstein basis from four values.
    x,y,z,w = [f(Q(i,3)) for i in I]
    # 27y=8x+12B1+6B2+w, 27z=x+6B1+12B2+8w.
    p,q = 27*y-8*x-w,27*z-x-8*w
    coeff = (x,(2*p-q)/36,(2*q-p)/36,w)
    assert min(coeff)>0, coeff
    return min(coeff)


def test():
    groups = [k for k in product(I,repeat=6) if len(set(k))==4 and
              all(k.index(i)<k.index(i+1) for i in range(3))]
    assert len(groups)==65
    m0 = min(H**3-27*abs(wedge(partition(k))) for k in groups)
    print('Integral grouping margin:',m0)
    assert m0>22
    B = 1/a+1/b+1/c
    h = (1+c/b+b/c-1)/(2*B)
    L = [(1-h/x)/y for x,y in [(a,a),(b,c),(c,b)]]
    L = [x/max(L) for x in L]
    assert min(L)>0 and H-L[0]*s>0
    print('Star coefficients:',*L)
    lower = H**3
    for pattern in product(range(3),repeat=3):
        for mask in product([0,1],repeat=3):
            def value(t,sign):
                T = partition((*pattern,0,1,2))
                for k in range(3):
                    w = t*L[k] if mask[k] else 1
                    T[k][3] = w
                    T[k][pattern[k]] = 1-w
                return (H-t*L[0]*s)**3+sign*27*wedge(T)
            for sign in [-1,1]:
                lower = min(lower,check_cubic(lambda t:value(t,sign)))
    assert lower>Q(19,10000)
    print('Minimum Bernstein coefficient:',lower)
    print('PASS: 65 partitions and 432 cubics.')


def extra():
    # A different positive linear dependence on the opposite triangle.
    B = 1/a+1/b+1/c
    u,v,w = [B+1/x for x in (a,b,c)]
    x = (c*u+b*(v-w))/(b*b+c*c)
    y = (b*u-c*(v-w))/(b*b+c*c)
    z = (v-b*x)/a
    assert min(x,y,z)>0 and (c*x+b*y,b*x+a*z,c*y+a*z)==(u,v,w)
    D = x*y*z*a*(b*b+c*c)
    value = sum(t*(G[j][k]*G[0][j]+G[k][j]*G[0][k]-G[j][k]*G[k][j]
                   +s*int((j,k)==(2,3))) for t,(j,k) in zip((x,y,z),E[3:]))
    assert 0 < value < Q(724,100) and 27*D > Q(753,100)**3
    print('PASS: the reweighted triangle requires a sum > 7.53, but its value is < 7.24.')

    # Average the four rotated inequalities. Check the entire scaled ray.
    g = value-z*s
    M = Q(4168,1000)
    d0 = Q(7535,1000)
    g0 = Q(6013,1000)
    f0 = Q(2995,1000)
    weights = {e:0 for e in E}
    perm = list(I)
    for _ in I:
        for (i,j),wgt in zip(E[3:],(x,y,z)):
            weights[tuple(sorted((perm[i],perm[j])))] += wgt
        perm = [cycle[j] for j in perm]
    for i,j in E:
        assert weights[i,j]==(2*z if i//2==j//2 else x+y)
    assert max(weights.values())<M
    assert 27*D>d0**3 and g<g0 and F>f0
    lo,hi = Q(99999,100000),Q(13,10)
    assert tree>64*lo**3 and hi**2*f0>5
    assert f0-4*g0/M<0
    def quadratic(t):
        return f0*t*t+4*(d0*t-g0*t*t)/M
    assert quadratic(lo)>Q(4455,1000)>Q(89,20)
    assert quadratic(hi)>Q(4709,1000)>Q(89,20)
    print('PASS: H > 89/20 at every admissible scale of this shape.')


if __name__=='__main__':
    test()
    extra()
