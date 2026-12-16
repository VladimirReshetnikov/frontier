"""Exact certificate for the square inequality. Python 3.9+, standard library.

Every coefficient is an integer. No sample points, rounding or subdivision
heuristics enter the computation. Indices 0..3 denote u and 4..7 denote v.
"""
from itertools import product
from math import comb, prod

I = range(4)
BOX = list(product(range(3), repeat=6))
DEN = 4**8
WEIGHT = 2**5 * 60 * 4**5


def numerator(j):
    # r_i and A_i scaled by 16. Evaluate on the grid 0,1/2,1 in z=2*deficit.
    keep = [k for k in range(8) if k not in (0, j)]
    grid = {}
    for key in BOX:
        p = [0]*8
        for k, val in zip(keep, key):
            p[k] = val
        x = [4-c for c in p[:4]]
        y = [4-c for c in p[4:]]
        r = [x[i]*y[i] for i in I]
        V = -12*prod(r)
        for i in I:
            n, d, b = (i+1)%4, (i+2)%4, (i+3)%4
            A = (x[d]*(x[n]+x[b]-4) + y[d]*(y[n]+y[b]-4)
                 + x[b]*y[n] + 16-x[n]*y[b])
            V += A*prod(r[k] for k in I if k != i)
        grid[key] = V, prod(r)
    # Recover ordinary power coefficients in all six variables, grid spacing 1/2.
    for k in range(6):
        for key in BOX:
            if key[k]:
                continue
            a,b,c = keys = [key[:k]+(s,)+key[k+1:] for s in range(3)]
            cols = list(zip(*(grid[t] for t in keys)))
            grid[b] = tuple(4*y-3*x-z for x,y,z in cols)
            grid[c] = tuple(2*(x-2*y+z) for x,y,z in cols)
    for key,(V,D) in grid.items():
        if (V and not 2 <= sum(key) <= 8) or (D and sum(key)>6):
            raise ArithmeticError('unexpected degree')
    return grid


def radial(grid, axis):
    # Substitute z_axis=t and z_other=t*s. Form 16*N/t^2 - D.
    values = {(k+(l,)):0 for k in product(range(3),repeat=5) for l in range(7)}
    for key,(V,D) in grid.items():
        w = key[:axis]+key[axis+1:]
        if V:
            values[w+(sum(key)-2,)] += 16*V
        if D:
            values[w+(sum(key),)] -= D
    return values


def bernstein(values):
    # Scaled Bernstein coefficients. Each 3-entry row is split exactly
    # at 1/2, storing the two halves in six consecutive positions.
    for axis in [5,0,1,2,3,4]:
        n = 6 if axis==5 else 2
        scale = 60 if n==6 else 2
        out = {}
        for key in values:
            if key[axis]:
                continue
            def at(k):
                return key[:axis]+(k,)+key[axis+1:]
            row = [sum(values[at(k)]*(scale*comb(i,k)//comb(n,k))
                       for k in range(i+1)) for i in range(n+1)]
            if n==2:
                a,b,c = row
                mid = a+2*b+c
                row = [4*a,2*(a+b),mid,mid,2*(b+c),4*c]
            for i,x in enumerate(row):
                out[at(i)] = x
        values = out
    return values


def main():
    count = 0
    print('j    minimum scaled coefficient for each choice of largest coordinate')
    for j in (4,1,6,3):
        grid = numerator(j)
        minima = []
        for k in range(6):
            B = bernstein(radial(grid,k))
            if len(B) != 6**5*7 or min(B.values()) <= 0:
                raise ArithmeticError((j,k,min(B.values())))
            count += len(B)
            minima.append(min(B.values()))
        print(j,'  ',*minima)
    print('total',count, 'scale',DEN*WEIGHT)
    print('PASS')


if __name__=='__main__':
    main()
