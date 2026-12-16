#!/usr/bin/env python3
"""Verify the grid constants in Section 5 with rational upper endpoints."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import comb, isqrt

if not __debug__:
    raise RuntimeError('Assertions are required for certificate verification.')


def ceil_root(v):
    """Round the nonnegative square root upwards on a decimal grid."""
    scale = 10 ** 18
    t = isqrt(v.numerator * scale**2 // v.denominator)
    ans = Q(t + 1, scale)
    assert (ans - Q(1, scale))**2 <= v < ans**2
    return ans


def streamed(m):
    g = 2**m
    cost = ceil_root(Q(4*g+10, 9*g))
    for j in range(4):
        h = g ** (2**j)
        star = (h-1) * (2*h-1)
        rest = Q((h-1)*(h-2)*(h+1), 4)
        cost += ceil_root(2**(j+1) * (star + Q(4, 9)*rest) / comb(h*h, 2))
    cost += 4 * ceil_root(32) / g**8
    return ceil_root(2*(m+1)) * cost


def affine_supports(triples):
    """Form supports using sets of crossing edges in each of seven merges."""
    points = set(range(9))
    assert set().union(*triples) == points
    parts = [tuple(map(set, triples))]
    for x, y, z in triples:
        parts.extend([({y}, {z}, points - {y,z}),
                      ({x}, {y,z}, points - {x,y,z})])
    edges = list(combinations(sorted(points), 2))
    weights = set(permutations((0,4,4))) | set(permutations((2,3,4)))
    for blocks in parts:
        crossing = [{tuple(sorted((u,v))) for u in a for v in b}
                    for a,b in combinations(blocks, 2)]
        for w in weights:
            vector = {edge: coeff for coeff, cut in zip(w, crossing) for edge in cut}
            yield tuple(vector.get(e, 0) for e in edges)


def affine_bound():
    # Orders within a line determine its first merge.
    lines = [
        [(0,1,2), (3,4,5), (6,7,8)],
        [(0,3,6), (1,4,7), (2,5,8)],
        [(0,5,7), (1,3,8), (2,4,6)],
        [(0,4,8), (2,3,7), (1,5,6)]]
    supports = [list(affine_supports(row)) for row in lines]
    assert all(len(menu)==63 for menu in supports)
    maxima = [max(sum((x+y)**2 + 4*x*y for x,y in zip(v,w)) for v in a for w in b)
              for a,b in combinations(supports, 2)]
    assert maxima == [1494] * 6
    bound = Q(sum(maxima), 3*16**2)
    assert bound == Q(747,64)
    print('Pair maxima', maxima, 'squared norm bound', bound)
    return bound * Q(100001,100000)**2


def cached(g, d):
    # Table construction from g^2 to g. The last row uses successive leg transforms.
    n = [(g+j)//9 for j in range(9)]
    e = comb(g,2)
    make2 = 1 - Q(comb(g-max(n),2),e)
    merge2 = d * Q(sum(a*a*b*b for a,b in combinations(n,2)),e*e)
    leg2 = Q(g*(g-1)+1,comb(g*g,2))
    assert Q(e*(g+1),2*comb(g*g,2)) == Q(1,2*g)
    row2 = max(leg2, make2/(2*g), merge2/(2*g))
    lg = Q(((g+1)**8192 - 1).bit_length(),8192)
    scale = ceil_root(2*lg)
    return (scale*(ceil_root(2*row2)+ceil_root(Q(2,g))),
            scale*ceil_root(make2), scale*ceil_root(merge2),
            scale*Q(6,g))


def verify():
    times = [streamed(m) for m in range(5,10)]
    for m,t,cap in zip(range(5,10),times,[300101,294684,297221,304010,313075]):
        assert t < Q(cap,100000)
        print('Streamed, m =',m,'upper',float(t))
    d = affine_bound()
    values = {g:cached(g,d) for g in range(9,81)}
    for col,(label,base,cap) in enumerate([
            ('last build',9,1762262), ('form groups',73,1700613),
            ('merge',80,1826884), ('earlier builds',9,1719000)]):
        cost,g = max((row[col],g) for g,row in values.items())
        print('Cached',label,'at',g,'upper',float(cost))
        assert g==base and cost < Q(cap,1000000)
    p = max(times)
    c = max(max(row) for row in values.values())
    for loss,stream,cache in [(1,3131,1827), (Q(12,11),3270,1909), (10,9901,5778)]:
        print('Loss squared',loss,'upper',float(p*ceil_root(loss)),float(c*ceil_root(loss)))
        assert p*ceil_root(loss) < Q(stream,1000)
        assert c*ceil_root(loss) < Q(cache,1000)
    assert 2*p < Q(6262,1000) and 2*c < Q(3654,1000)
    assert Q(754,100)*Q(1827,1000) < Q(1378,100)
    print('All coefficient bounds passed.')


if __name__ == '__main__':
    verify()
