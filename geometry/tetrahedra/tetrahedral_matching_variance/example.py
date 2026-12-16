#!/usr/bin/env python3
"""Exact arithmetic for the obstruction to uncompensated linear tests."""
from fractions import Fraction as F
from itertools import permutations
from math import prod

if not __debug__:
    raise SystemExit("Enable assertions.")

I = range(4)
G = [[F(x,10) for x in row] for row in
     [[0,13,10,9], [13,0,10,9], [6,12,0,14], [14,7,11,0]]]
assert all(sum(row) == F(16,5) for row in G)
gp = prod(G[i][j] for i,j in permutations(I,2))
assert gp == F(464837373,312500000)
assert F(1033,1000)**12 < gp < F(1034,1000)**12
assert G[0][1] == G[1][0] and G[0][2:] == G[1][2:]
assert G[2][0]*G[3][0] == G[2][1]*G[3][1]
assert G[2][3]*G[3][2] < G[0][1]*G[1][0]

def det3(X):
    return sum((j-i)*(k-i)*(k-j)//2*X[0][i]*X[1][j]*X[2][k]
               for i,j,k in permutations(range(3)))

B = [sum(1/G[i][j] for i in I if i != j) for j in I]
lap = [[B[j] if i==j else -1/G[i][j] for j in I] for i in I]
tree = det3([[lap[i][j]-lap[i][3] for j in range(3)] for i in range(3)])/64
assert tree == F(15888875,15891876) < 1
R = F(25,6)
cubes = [27*(G[i][j]*G[j][k]*G[k][i]+G[i][k]*G[k][j]*G[j][i])
         for m in I for i,j,k in [sorted(set(I)-{m})]]
assert max(cubes) == F(34479,500) < R**3
J = sum(G[0][i]/G[i][0] for i in (1,2,3))
L = [(2*B[0]-(J-1)/G[0][j])/G[j][0] for j in (1,2,3)]
g = F(1034,1000)
assert F(378,100)**3 > 54
beta_lower = 2*(R-F(378,100)*g)/(R-3*g*g)
assert L[1] > 0 and L[0]/L[1] == F(1140,2179) < F(53,100) < beta_lower
print("g^12 =",gp)
print("W/g^3 =",tree)
print("Largest D_i^3 =",max(cubes))
print("L_01/L_02 =",L[0]/L[1])
print("Lower bound on beta =",beta_lower)
print("PASS. The uncompensated test fails on this matrix.")
