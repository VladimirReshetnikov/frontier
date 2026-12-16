"""Small exact computations for the two algebraic parts of the paper.

The first part stores multilinear polynomials explicitly modulo 2^P.
Its assignment sum uses the count of extensions of each monomial.
The second part lifts nonzero residues in a fixed cubic extension.
No probabilistic steps or third-party packages are needed.
"""
from collections import defaultdict
from itertools import product
from math import comb
from random import Random
from sketch import run, dot


class Algebra:
    def __init__(self, a):
        self.a = a
        self.mod = 2**(a+1)

    def add(self, A, B, scale=1):
        out = A.copy()
        for s, b in B.items():
            z = (out.get(s,0) + scale*b) % self.mod
            if z:
                out[s] = z
            else:
                out.pop(s, None)
        return out

    def mul(self, A, B):
        out = defaultdict(int)
        for m,u in A.items():
            for n,v in B.items():
                out[m|n] += u*v
        return {m:c%self.mod for m,c in out.items() if c%self.mod}

    def xor(self, values):
        out = {}
        for f in values:
            out = self.add(self.add(out,f), self.mul(out,f), -2)
        return out

    def moments(self, polys, cap):
        # Coefficients of product of (1+z f_i), stopping at cap.
        table = [{0:1}]+[{} for _ in range(cap)]
        for f in polys:
            for j in range(cap,0,-1):
                table[j] = self.add(table[j],self.mul(table[j-1],f))
        return table

    def invert(self, moments, target):
        result = {}
        for j in range(target,len(moments)):
            result = self.add(result,moments[j],(-1)**(j-target)*comb(j,target))
        return result

    def integrate(self,A):
        return sum(c*(1 << (self.a-m.bit_count())) for m,c in A.items()) % self.mod

    def levels(self,polys,k):
        words = [sum((sum(c for m,c in f.items() if m&x==m)%self.mod)<<i
                     for i,f in enumerate(polys)) for x in range(1 << self.a)]
        hist,table = run(words,len(polys),k,self.a)
        rows = table[0,len(polys)]
        tests = [self.xor([f for j,f in enumerate(polys) if mask>>j&1]) for mask in rows]
        short = self.moments(tests,len(rows))
        accept = {}
        for t in range(len(rows)+1):
            if 5**t*29**len(rows) <= 4**t*30**len(rows):
                accept = self.add(accept,self.invert(short,t))
        long = self.moments(polys,2*k)
        levels = [self.mul(accept,self.invert(long,t)) for t in range(k+1)]
        assert [self.integrate(f) for f in levels] == hist
        return levels, words


def joint():
    rng = Random(44)
    a = 4
    ring = Algebra(a)
    for test in range(6):
        def poly():
            return ring.xor([{rng.randrange(16):1} for _ in range(rng.randrange(1,5))])
        k = 1+test%2
        U, u = ring.levels([poly() for _ in range(5)],k)
        V, v = ring.levels([poly() for _ in range(7)],k)
        table = []
        for i,j in product(range(k+1),repeat=2):
            got = ring.integrate(ring.mul(U[i],V[j]))
            want = sum(x.bit_count()==i and y.bit_count()==j for x,y in zip(u,v))
            assert got == want
            table.append(got)
        print("Joint levels",test+1,"K",k,table)


def extension():
    # Ring (Z / 2^P Z)[u]/(u^3+u+1).
    P = 6
    m = 1 << P
    def mul(x,y):
        z = [0]*5
        for i,j in product(range(3),repeat=2):
            z[i+j] += x[i]*y[j]
        for j in [4,3]:
            z[j-3] -= z[j]
            z[j-2] -= z[j]
        return tuple(b % m for b in z[:3])

    def power(x,n):
        t = (1,0,0)
        for _ in range(n):
            t = mul(t,x)
        return t

    omega = []
    for n in range(1,8):
        w = tuple(n>>j&1 for j in range(3))
        for _ in range(P):
            w = power(w,8)
        assert power(w,7)==(1,0,0)
        omega.append(w)
    assert len(set(omega))==7

    # Product of three local polynomials, sum over the three basis indices.
    def value(poly,w):
        return tuple(sum(c*power(w,j)[h] for j,c in enumerate(poly))%m
                     for h in range(3))
    u = (0,1,0)
    inputs = [[7,-3,4],[1,2],[5,8,4,-6]]
    out = []
    for t in range(7):
        total = 0
        for w in omega:
            A,B,C = [value(p,w) for p in inputs]
            phase = power(w,(-t)%7)
            for i,j,l in product(range(3),repeat=3):
                total += A[i]*B[j]*C[l]*mul(phase,power(u,i+j+l))[0]
        out.append((total*pow(7,-1,m))%m)
    expected = [0]*7
    for i,j,l in product(*[range(len(p)) for p in inputs]):
        expected[i+j+l] += inputs[0][i]*inputs[1][j]*inputs[2][l]
    assert out == [c%m for c in expected]
    print("Scalar extension result modulo 64",out)


if __name__ == "__main__":
    joint()
    extension()

