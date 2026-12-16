#!/usr/bin/env python3
"""Exact arithmetic for the examples in Section 7."""
from itertools import permutations
from fractions import Fraction as Q
if not __debug__: raise SystemExit('Please enable assertions.')
I=range(4)
def check(G,R):
    n=G[0][1]+G[0][2]+G[0][3]
    assert 3<=n<=Q(57,10) and all(sum(row)==n for row in G)
    assert all((G[i][j]>0 if i!=j else G[i][j]==0) for i in I for j in I)
    # Determinant of the restriction of the column Laplacian.
    B=[sum(1/G[j][i] for j in I if j!=i) for i in I]
    A=[[B[i] if j==i else -1/G[i][j] for j in I] for i in I]
    W=Q(0)
    for j,k,l in permutations(range(3)):
        W+=(k-j)*(l-j)*(l-k)*(A[0][j]-A[0][3])*(A[1][k]-A[1][3])*(A[2][l]-A[2][3])/128
    assert 0<W<=1
    L=[];P=[]
    for i in I:
        J=sum(G[i][j]/G[j][i] for j in I if j!=i)
        L.append([0 if i==j else (2*B[i]-(J-1)/G[i][j])/G[j][i] for j in I])
        j,k,l=sorted(set(I)-{i})
        P.append((G[j][k]*G[k][l]*G[l][j]+G[j][l]*G[l][k]*G[k][j])/2)
    assert 54*max(P)<R**3
    rho=[L[i][1-i]/max(L[i]) for i in [0,1]]
    return W,P,rho,n,L
def box(x):
    den=10**14
    a,b=0,4*den
    assert 0<x<64
    while b-a>1:
        m=(a+b)//2
        if m**3 <= den**3*x:a=m
        else:b=m
    return Q(a,den),Q(b,den)
def matrix(rows,d):
    return [[Q(x,d) for x in row] for row in rows]
G=matrix([[0,380,1505,1505],[1110,0,1140,1140],[1085,1431,0,874],[1085,1431,874,0]],1000)
W,P,rho,n,L=check(G,Q(426,100))
assert Q(9980,10000)<W<Q(9981,10000) and max(P)==Q(1430289525,10**9)
assert n==Q(339,100)
assert -Q(20,1000)<rho[0]<-Q(19,1000) and rho[1]==1
print('Signed example',float(W),float(max(P)),float(rho[0]),float(rho[1]))
R=Q(42611,10000)
G=matrix([[0,129040,92967,91583],[129040,0,91583,92967],[69914,118523,0,125153],[118523,69914,125153,0]],100000)
W,P,rho,n,L=check(G,R)
assert Q(99998,100000)<W<1 and n==Q(31359,10000)
assert 54*max(P)<Q(3931,1000)**3
assert L[0][2]==max(L[0]) and L[1][3]==max(L[1])
T=sum(P)/4
assert 54*T>((8*T+1)/n)**3
t0,t1=box(T)
assert min(rho)>0
lhs=sum(r*box(p)[1] for r,p in zip(rho,P))/2
denom=R-(8*T+1)/n
assert denom>0
rhs=2*t0*(R-box(Q(54))[1]*t1)/denom
assert lhs<Q(64951,100000)<Q(64953,100000)<rhs
print('Limit example',float(W),float(lhs),float(rhs))
print('PASS. Decimal values above are only for display.')
