#!/usr/bin/env python3
"""Test local row and column summation against direct four-site contraction.

Uses the same integral fields as check_crossing. To check the grid logic
independently of the energy bounds it factors completed small matrices by
Gaussian elimination in F_101. No claimed asymptotic runtime for this code.
"""
if not __debug__:
    raise RuntimeError("Run the finite checks with assertions enabled.")

from itertools import product
from random import Random
from math import comb
from check_crossing import states, field, inverse_pascal, sign, energy, choose

MOD = 101

def factor(matrix):
    """Exact outer products, indexed by the contraction label."""
    A = [row.copy() for row in matrix]
    out = []
    for j in range(len(A[0])):
        i = next((i for i, row in enumerate(A) if row[j]), None)
        if i is None:
            continue
        u = [row[j] for row in A]
        v = [x * pow(A[i][j], -1, MOD) % MOD for x in A[i]]
        A = [[(a-b*c) % MOD for a,c in zip(row,v)] for b,row in zip(u,A)]
        out.append((u,v))
    assert all(not any(row) for row in A)
    return out

def make_pieces(x, y, stride):
    h,e = 4,4
    down = states(h)[1:]
    fixed = [J for J in down if energy(J)==h][:x]
    low = states(e)[:y]
    assert len(fixed)==x and len(low)==y
    W = {(u,i):sign(comb(len(i),2)+sum(i))*sum(inverse_pascal(t,u)*inverse_pascal(t,i) for t in down)
         for u in fixed for i in down}
    entries = list(product(range(x),range(y),range(y),range(x)))
    def split(s,a,b,c,d):
        alpha, beta = low[b],low[c]
        return sum(W[fixed[a],I]*field(I,alpha,t)*field(fixed[d],t,beta)*
                   sign(j)*choose(energy(I)+h-1,j)
                   for I in down for t in states(h+e+s)
                   for j in [h+energy(alpha)+s-energy(t)])%MOD
    last = dict.fromkeys(entries,0)
    for step in list(range(-h-e-1+stride,h+e,stride))+[h+e]:
        nxt = {u:split(step,*u) for u in entries}
        A = {u:(nxt[u]-last[u])%MOD for u in entries}
        last = nxt
        if not any(A.values()):
            continue
        # Row order: a,b | c,d. Column order: a,c | b,d.
        row = factor([[A[a,b,c,d] for c,d in product(range(y),range(x))]
                      for a,b in product(range(x),range(y))])
        col = factor([[A[a,b,c,d] for b,d in product(range(y),range(x))]
                      for a,c in product(range(x),range(y))])
        yield row,col
    assert all(last[a,b,c,d]==int(a==d and b==c) for a,b,c,d in entries)

def trial(rng,x,y,pieces):
    # (top horizontal, bottom horizontal, left vertical, right vertical)
    T,B,L,R = (rng.randrange(1,4) for _ in range(4))
    def table(n,m,d):
        return [[[rng.randrange(MOD) for _ in range(d)] for _ in range(m)] for _ in range(n)]
    U,V,W,Z = table(T,L,x),table(T,R,y),table(B,L,y),table(B,R,x)
    direct = sum(U[t][l][a]*V[t][r][b]*W[p][l][b]*Z[p][r][a]
                 for t,p,l,r,a,b in product(*map(range,(T,B,L,R,x,y)))) % MOD
    def combine(A,B,i,j,left,right,vec):
        return sum(A[k][i][u]*B[k][j][v]*vec[u*right+v]
                   for k,u,v in product(range(len(A)),range(left),range(right))) % MOD
    def trans(A):
        return list(zip(*A))
    total = 0
    for rows,cols in pieces:
        row = sum(combine(U,V,l,r,x,y,u)*combine(W,Z,l,r,y,x,v)
                  for l,r in product(range(L),range(R)) for u,v in rows)%MOD
        col = sum(combine(trans(U),trans(W),t,p,x,y,u)*combine(trans(V),trans(Z),t,p,y,x,v)
                  for t,p in product(range(T),range(B)) for u,v in cols)%MOD
        assert row == col
        def cost(a,b,k):
            return ((a-1).bit_length()+(b-1).bit_length()+(k-1).bit_length())**2
        total += row if cost(L,R,len(rows)) <= cost(T,B,len(cols)) else col
    assert total%MOD == direct

def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    rng = Random(20261214)
    for x,y,stride in [(2,2,1),(2,4,3),(2,3,4)]:
        pieces = list(make_pieces(x,y,stride))
        for _ in range(40):
            trial(rng,x,y,pieces)
        print(x,y,'stride',stride,'nonzero pieces',len(pieces),'passed 40 grids')
    print('120 exact grid tests passed.')

if __name__=='__main__':
    main()
