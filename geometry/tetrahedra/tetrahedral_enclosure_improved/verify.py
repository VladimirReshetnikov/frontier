#!/usr/bin/env python3
"""Exact arithmetic audit for tetrahedral_improvement.tex.

This checks the finite arithmetic and elementary determinant/vertex facts.
The continuous geometric implications are proved in the accompanying paper.
Only the Python standard library is required.
"""
from fractions import Fraction as F
from itertools import permutations, product


def det3(rows):
    a, b, c = rows
    return (a[0] * (b[1]*c[2] - b[2]*c[1])
            - a[1] * (b[0]*c[2] - b[2]*c[0])
            + a[2] * (b[0]*c[1] - b[1]*c[0]))


def check_certificate(name, R, eps, s, b):
    assert R > 3 and 0 < eps < F(1, 3) and 0 < s < 1
    C = (1+s*(eps-F(2, 3))) * (1+s*(eps+F(1, 3)))**2
    checks = {
        '54 - ((b+3)/2)^3': 54-((b+3)/2)**3,
        'C - (R/3)^3': C-(R/3)**3,
        '(1/3-eps)*b - 2*eps*R': (F(1, 3)-eps)*b-2*eps*R,
        '(1-3*eps)*b - 9*eps - R': (1-3*eps)*b-9*eps-R,
    }
    print(name)
    print(f'  R={R}; eps={eps}; s={s}; b={b}; C={C}')
    for label, margin in checks.items():
        assert margin > 0, (label, margin)
        print(f'  {label}: {margin} > 0')
    print(f'  Certified endpoint: {27/R} = {float(27/R):.12f}')
    return 27/R, checks


simple, _ = check_certificate('Simple certificate', F(757,250), F(1,15), F(7,25), F(91,20))
refined, margins = check_certificate('Refined certificate', F(30291,10000), F(337,5000), F(7,25), F(9119,2000))
assert list(margins.values()) == [F(36069841,64000000000), F(23371922552389,421875000000000000),
                                  F(120630053,150000000), F(18691,10000000)]
assert F(9,2) < refined == F(90000,10097) < simple == F(6750,757) < 9
print('All reported rational margins and interval comparisons: PASS')

# Check the affine star-coordinate simplex and the cuboctahedron vertices.
e = [tuple(int(i==j) for i in range(4)) for j in range(4)]
for i in range(4):
    js = [j for j in range(4) if j != i]
    verts = [tuple(z[i]+z[j] for j in js) for z in e]
    assert set(verts) == {(1,1,1), (1,0,0), (0,1,0), (0,0,1)}
    diffs = [tuple(x-y for x,y in zip(p,verts[0])) for p in verts[1:]]
    assert F(abs(det3(diffs)),6) == F(1,3)
P = verts
D = {tuple(x-y for x,y in zip(p,q)) for p in P for q in P if p!=q}
expected = {v for v in product((-1,0,1), repeat=3) if sum(abs(x) for x in v)==2}
assert D == expected and len(D)==12
# Verify square and triangle facets have the expected vertex sets and areas.
# Normals need not be unit for these finite face-membership checks.
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def sub(x,y): return tuple(a-b for a,b in zip(x,y))
def cross(x,y): return (x[1]*y[2]-x[2]*y[1], x[2]*y[0]-x[0]*y[2], x[0]*y[1]-x[1]*y[0])
def norm2(x): return dot(x,x)
for i in range(3):
    for sign in (-1,1):
        n=tuple(sign*int(i==j) for j in range(3))
        face={v for v in D if dot(n,v)==1}
        assert len(face)==4
        # Square diagonal lengths both 2; all four sides sqrt(2).
        lengths=sorted(norm2(sub(v,w)) for v,w in permutations(face,2))
        assert lengths==[2]*8+[4]*4
for n in product((-1,1), repeat=3):
    face=[v for v in D if dot(n,v)==2]
    assert len(face)==3
    assert norm2(cross(sub(face[1],face[0]),sub(face[2],face[0])))==3
    # Triangle of either P or -P has the same normal and area.
    candidates=[P,[tuple(-x for x in v) for v in P]]
    faces=[[v for v in Q if dot(n,v)==max(dot(n,p) for p in Q)] for Q in candidates]
    tri=[f for f in faces if len(f)==3]
    assert len(tri)==1
    f=tri[0]
    assert norm2(cross(sub(f[1],f[0]),sub(f[2],f[0])))==3
print('Four star-coordinate tetrahedra and cuboctahedron face identities: PASS')

# Reduced incidence determinant bound used in the cube lower bound.
roots=[tuple(int(k==i)-int(k==j) for k in range(3)) for i in range(4) for j in range(4) if i!=j]
counts={-1:0,0:0,1:0}
for cols in product(roots, repeat=3):
    d=det3(cols)  # determinant equals its transpose
    assert d in counts
    counts[d]+=1
assert sum(counts.values())==12**3
print(f'Cube determinant triples: {sum(counts.values())}; counts {counts}: PASS')
print('All checks passed. The analytic proof is in tetrahedral_improvement.tex.')
