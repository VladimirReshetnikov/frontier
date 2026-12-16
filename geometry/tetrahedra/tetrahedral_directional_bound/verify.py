#!/usr/bin/env python3
"""Exact arithmetic checks for tetrahedral_directional_bound.tex.

This checks the finite certificate and elementary algebra, not the continuous
geometric proof or the standard mixed-volume axioms. Standard library only.
"""
from fractions import Fraction as F
from itertools import product
from math import prod


def check(label, margin):
    assert margin > 0, (label, margin)
    print(f"{label}: {margin} > 0 (approx. {float(margin):.12g})")


def gap_pattern(d):
    d1, d2, d3 = d
    values = [F(0), d1, d1+d2, d1+d2+d3]
    top_mean = sum(values[1:])/3
    mean = sum(values)/4
    return ([x-top_mean for x in values], values[-1]-mean, mean-values[0])


W = [(-F(1),F(0),F(0),F(0)),
     (-F(2,3),-F(2,3),F(1,3),F(1,3)),
     (-F(1,3),-F(1,3),-F(1,3),F(2,3))]
for k in range(3):
    d = tuple(F(i == k) for i in range(3))
    w, plus, minus = gap_pattern(d)
    assert tuple(w) == W[k]
    assert plus == F(k+1,4) and minus == F(3-k,4)
print('Gap and centered-support identities: PASS (three basis vectors)')

R = F(7653,2500)
b = F(9119,2000)
rho = (R/3)**3
alpha, beta = F(2547,10000), F(581,10000)
e = [F(201,10000), F(983,10000), F(353,2000)]
s = [F(51,50), F(2,5), F(2,5)]
assert e == [(alpha-3*beta)/4, (alpha-beta)/2, (3*alpha-beta)/4]
assert alpha == 3*e[1]-2*e[0] and beta == e[1]-2*e[0]
assert e[2] == 2*e[1]-e[0]
assert all(x > 0 for x in [R-3,b,alpha,beta,*e,*s])
print(f'R = {R}; rho = {rho}; alpha = {alpha}; beta = {beta}')
for k in range(3):
    factors = [1+s[k]*(e[k]+v) for v in W[k]]
    check(f'Pattern {k+1}: min of four factors', min(factors))
    check(f'Pattern {k+1}: product of last three minus rho', prod(factors[1:])-rho)
    assert min(factors) == [F(251,500000), F(57949,75000), F(14059,15000)][k]
    assert prod(factors[1:])-rho == [F(39830499343251,125000000000000000),
        F(13022424349,421875000000000), F(378979020763,3375000000000)][k]
check('Star bound margin', 54-((b+3)/2)**3)
check('Derivative margin', (F(1,3)+beta)*b-2*alpha*R)
check('f(3)-R', (1+3*beta)*b-9*alpha-R)
assert (F(1,3)+beta)*b-2*alpha*R == F(67609501,300000000)
assert (1+3*beta)*b-9*alpha-R == F(14417,20000000)
upper = 27/R
prior = F(90000,10097)
low = F(9,2)
assert upper == F(22500,2551)
assert low < upper < prior < 9
check('Improvement over attached report', prior-upper)
print(f'Certified endpoint = {upper} = {float(upper):.12f}')
print(f'Width reduction relative to attached report: {float(100*(prior-upper)/(prior-low)):.8f}%')
print(f'Width reduction relative to classical interval: {float(100*(9-upper)/(9-low)):.8f}%')

# Independent exact checks of the finite geometry used for the lower bound.
def det3(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])
            -a[1]*(b[0]*c[2]-b[2]*c[0])
            +a[2]*(b[0]*c[1]-b[1]*c[0]))

roots = [tuple(int(i==p)-int(i==q) for i in range(3))
         for p in range(4) for q in range(4) if p != q]
counts = {-1:0,0:0,1:0}
for a,b,c in product(roots, repeat=3):
    d = det3(a,b,c)
    assert abs(d) <= 1
    counts[d] += 1
assert counts == {-1:384,0:960,1:384}
print(f'Reduced incidence determinants: {sum(counts.values())} triples, {counts}: PASS')

# Check vertex coordinates of the simplex in the four star maps.
for i in range(4):
    other = [j for j in range(4) if i != j]
    points = [tuple(int(k==i)+int(k==j) for j in other) for k in range(4)]
    cols = [tuple(points[k][j]-points[0][j] for j in range(3)) for k in (1,2,3)]
    assert abs(det3(*cols)) == 2
    diff = {tuple(x[j]-y[j] for j in range(3)) for x in points for y in points if x!=y}
    assert diff == {p for p in product((-1,0,1), repeat=3) if sum(abs(x) for x in p)==2}
print('Four star maps and cuboctahedron vertex differences: PASS')
print('All finite checks passed. See the paper for the analytic proof.')
