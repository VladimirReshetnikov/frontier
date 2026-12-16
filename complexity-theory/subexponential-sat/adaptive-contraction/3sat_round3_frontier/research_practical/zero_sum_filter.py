"""Reference zero-sum half-grid over (Z/2^p)[u]/(u^4+u+1).

Elements are tuples of four coefficients in increasing degree order.
The degree-four example allows every nonpivot exponent b with 2b < 16.
The proof in the paper applies to larger residue fields as well.
"""
from itertools import product
from random import Random

ZERO = (0,0,0,0)
ONE = (1,0,0,0)


class Ring:
    def __init__(self, p):
        self.p = p
        self.mod = 1 << p

    def add(self, x, y):
        return tuple((a+b) % self.mod for a,b in zip(x,y))

    def neg(self, x):
        return tuple(-a % self.mod for a in x)

    def mul(self, x, y):
        a = [0]*7
        for i,t in enumerate(x):
            for j,v in enumerate(y):
                a[i+j] += t*v
        for i in (6,5,4):
            a[i-4] -= a[i]
            a[i-3] -= a[i]
        return tuple(t % self.mod for t in a[:4])

    def inv(self, x):
        # Inverse in the residue field followed by Newton lifting.
        y = ONE
        for _ in range(14):
            y = self.mul(y,x)
        for _ in range(self.p.bit_length()):
            y = self.mul(y, self.add((2,0,0,0), self.neg(self.mul(x,y))))
        if self.mul(x,y) != ONE:
            raise ArithmeticError("Nonunit")
        return y

    def grid(self, b):
        if b == 1:
            return [(ONE, ONE), (self.neg(ONE), self.neg(ONE))]
        if not 2 <= b <= 7:
            raise ValueError("Degree-four example requires b ≤ 7")
        residues = [tuple((x >> i) & 1 for i in range(4)) for x in range(16)]
        # Select b-1 distinct residues summing to a nonzero value.
        nodes = residues[:b-2]
        total = ZERO
        for z in nodes:
            total = self.add(total,z)
        mod2 = lambda x: tuple(u%2 for u in x)
        x = next(z for z in residues if z not in nodes and z != mod2(total))
        nodes.append(x)
        total = self.add(total,x)
        x = next(z for z in residues if z not in nodes and mod2(self.add(total,z)) not in nodes)
        nodes.extend([x, self.neg(self.add(total,x))])
        result = []
        for x in nodes:
            den = ONE
            for z in nodes:
                if z != x:
                    den = self.mul(den, self.add(x,self.neg(z)))
            result.append((x,self.inv(den)))
        return result


def extract(rows, beta, p):
    """Extract a homogeneous coefficient by streaming a projective grid."""
    if p < 1 or 1 not in beta or min(beta) < 1 or len(rows) != sum(beta):
        raise ValueError("Need positive targets summing to the row count and a singleton")
    if any(len(r) != len(beta) for r in rows):
        raise ValueError("Row length mismatch")
    pivot = beta.index(1)
    guard = beta.count(1)-1
    ring = Ring(p+guard)
    grid = [[(ONE,ONE)] if j==pivot else ring.grid(b) for j,b in enumerate(beta)]
    answer = ZERO
    for assignment in product(*grid):
        value = ONE
        for x, weight in assignment:
            value = ring.mul(value, weight)
        for row in rows:
            t = ZERO
            for a,(x,weight) in zip(row,assignment):
                t = ring.add(t, ring.mul(a,x))
            value = ring.mul(value,t)
        answer = ring.add(answer,value)
    if any(x % (1<<guard) for x in answer):
        raise ArithmeticError("Divisibility failure")
    return tuple(x>>guard for x in answer)


def direct(rows, beta, p):
    ring = Ring(p)
    coeff = {tuple(0 for _ in beta):ONE}
    for row in rows:
        nxt = {}
        for deg, value in coeff.items():
            for j, a in enumerate(row):
                if deg[j] < beta[j]:
                    idx = deg[:j]+(deg[j]+1,)+deg[j+1:]
                    nxt[idx] = ring.add(nxt.get(idx,ZERO), ring.mul(value,a))
        coeff = nxt
    return coeff[beta]


def self_test():
    rng = Random(14124)
    n = 0
    for p in (1,3,8):
        for beta in ((1,), (1,1), (1,2), (2,1,3), (4,1), (1,5), (1,6),
                     (7,1), (1,1,1,3), (2,1,2,1), (1,1,4,2)):
            for _ in range(4):
                rows = [[tuple(rng.randrange(1<<p) for i in range(4)) for j in beta]
                        for r in range(sum(beta))]
                if extract(rows,beta,p) != direct(rows,beta,p):
                    raise ArithmeticError((p,beta))
                n += 1
    print("Verified", n, "packet coefficients")


if __name__ == "__main__":
    self_test()
