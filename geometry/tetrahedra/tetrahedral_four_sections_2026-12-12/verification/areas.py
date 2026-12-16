"""Exact projection data for polytopes in a specified tetrahedral frame.

Usage: python3 areas.py [points.txt]
Each nonempty line has four integers or fractions y_i >= 0 with sum 3.
The area-test theorem needs a minimum frame, which this utility does
not check. The uncompleted areas always give a direct volume lower
bound when all four facet centroids lie in the body.
"""
from fractions import Fraction as F
from itertools import product, combinations
import sys

def doubled(points):
    # Convex lower-left chain from leftmost to bottommost.
    points = sorted(set(points))
    assert min(x for x,y in points) == min(y for x,y in points) == 0
    chain = []
    for x,y in points:
        if chain and y >= chain[-1][1]:
            continue
        while len(chain) >= 2:
            (a,b),(c,d) = chain[-2:]
            if (c-a)*(y-b) > (d-b)*(x-a):
                break
            chain.pop()
        chain.append((x,y))
        if not y:
            break
    return sum(((x-u)*(v+y) for (u,v),(x,y) in zip(chain,chain[1:])),F(0))

def data(V):
    V=[tuple(map(F,w)) for w in V]
    if not V or not all(len(w)==4 and min(w)>=0 and sum(w)==3 for w in V):
        raise ValueError("Each row must have four nonnegative entries of sum 3")
    a=list(map(max,zip(*V)))
    assert min(a)>=1
    nu=F(3)/(sum(a)-3)
    assert 0<nu<=1
    X=[[(a[i]-w[i])*nu for i in range(4)] for w in V]
    missing,completed=[],[]
    for i,j in combinations(range(4),2):
        pts=[(x[i],x[j]) for x in X]
        missing.append(doubled(pts))
        completed.append(doubled(pts+[(0,1),(1,0)]))
    loss=sum(missing)-sum(completed)
    b=min(F(21,5)*(1-nu), F(21,50)+F(3,4)*(F(9,10)-nu))
    return nu,missing,completed,loss,b,(9-sum(missing))/nu**2

def show(V):
    nu,missing,completed,loss,b,B=data(V)
    print("nu",nu)
    print("Pairs 01 02 03 12 13 23")
    print("Twice the missing areas",*missing)
    print("Twice the completed missing areas",*completed)
    print("Defect",loss,"allowance",b)
    print("Strict test below five, assuming a minimum frame", loss<b+nu**2/1000)
    print("Normalized mixed volume", B)
    print("The input frame is not checked for minimality.")

def cube():
    return [(x,y,z,3-x-y-z) for x,y,z in product(range(2),repeat=3)]

if __name__=='__main__':
    if len(sys.argv)>1:
        with open(sys.argv[1],encoding="utf-8") as f:
            show([s.split() for s in f if s.strip()])
    else:
        V=cube()
        nu,_,_,e,_,B=data(V)
        assert (nu,e,B)==(1,0,6)
        print("Cube")
        show(V)
        V.append((2,F(1,2),F(1,2),0))
        nu,m,c,e,_,B=data(V)
        assert (nu,m[2],c[2],e,B)==(F(3,4),F(45,16),1,F(29,16),8)
        print("\nCube with one added point")
        show(V)
