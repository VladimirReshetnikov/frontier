#!/usr/bin/env python3
"""Exact arithmetic reference for the proposed finite interface.

Not a Lean implementation. A caller must supply the actual table coefficients
from the repository, in descending Horner order. Self-tests use toy tables.
The astronomical bounds are represented by integer exponents, not materialized.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt, gcd
from typing import Callable, Iterable, Sequence

G = tuple[Q, Q]

def add(z: G, w: G) -> G:
    return z[0]+w[0], z[1]+w[1]

def mul(z: G, w: G) -> G:
    return z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0]

def norm2(z: G) -> Q:
    return z[0]**2 + z[1]**2

def horner(coefficients: Sequence[G], z: G) -> G:
    v = (Q(0), Q(0))
    for c in coefficients:
        v = add(mul(v, z), c)
    return v

def lower(z: G, numerator: int, denominator: int) -> bool:
    assert numerator >= 0 and denominator > 0
    return denominator**2 * norm2(z) >= numerator**2

def prime(n: int) -> bool:
    return n >= 2 and all(n % i for i in range(2, isqrt(n)+1))

@dataclass(frozen=True)
class SuccinctBounds:
    q: int
    h: int
    K: int
    r: int
    E: int
    A: int
    C: int
    m: int
    T_exponent: int
    D_numerator_exponent: int
    B_factor: int
    B_exponent: int

    def materialize(self, max_bits: int = 1_000_000) -> tuple[int, int]:
        """Optional guard: never allocate the research-scale giant integers."""
        if max(self.D_numerator_exponent+1,
               self.B_factor.bit_length()+self.B_exponent) > max_bits:
            raise ValueError('Bounds intentionally too large to materialize')
        return (1 << self.D_numerator_exponent)//self.q, self.B_factor << self.B_exponent

def bounds(q: int, h: int, K: int) -> SuccinctBounds:
    assert q >= 8 and q % 8 == 0 and h >= 1 and K >= 1
    r = 36*K
    E = 10+18*(h+1)**2
    A = 64*(3*(1+r)**3+2*(1+2*r)**3)
    C = 8*r*A
    m = 64*q**3*C*r+(q+32)**4+E+32
    return SuccinctBounds(q,h,K,r,E,A,C,m,r*m,2*r*m,64*q*q,E+2*m)

def stage_mesh(q: int, D: int, B: int, J: int, K: int, c_ref: int) -> tuple[int,int,int,int]:
    """Return M,v,k*,S* for materialized input integers; bl=bit_length."""
    assert min(q,D,B,K,c_ref) >= 1 and J >= 0
    anchor = 1024*(J+12)**2
    M = 2048*(q*D+1)*(anchor+1)**2*(128*anchor-1)**2
    v = (8*B*c_ref).bit_length()+1
    k = max(550, v+526, (2*B).bit_length()+1)
    S = 2*K*(16*B*M+1)
    return M,v,k,S

def nodes(h: int, K: int, S: int) -> Iterable[G]:
    assert h >= 0 and K >= 1 and S > 0 and S % (2*K) == 0
    left = (S//(2*K))*(K+1)
    for i in range(left,2*S+1):
        for j in range(-h*S,h*S+1):
            yield Q(i,S), Q(j,S)

# table(d,o,k): actual descending coefficient list of ownTable(q*d,e_o,J,k).
Table = Callable[[int,int,int], Sequence[G]]

def pass_nodes(d: int, q: int, a: int, B: int, k: int, anchor: int,
               n_ordinals: int, grid: Callable[[], Iterable[G]], table: Table) -> bool:
    assert B > 0 and n_ordinals > 0 and q > 0 and gcd(a,q) == 1
    if not prime(d) or d % q != a % q:
        return False
    for o in range(n_ordinals):
        C = table(d,o,k)
        if not C:  # reject malformed or empty provider output
            return False
        for x,y in grid():
            if not lower(horner(C,(x-anchor,y)),4,B):
                return False
    return True

def first_twist(D: int, test: Callable[[int], bool]) -> int:
    """Bounded fold semantics: first passing d, or 0. No unbounded search."""
    for d in range(2,D+1):
        if test(d):
            return d
    return 0

def self_test() -> None:
    for q,h,K in [(8,1,1),(18480,100,32),(104000,2,10)]:
        x = bounds(q,h,K)
        assert Q(1,2)+Q(1,2*K) >= Q(1,2)+Q(9,x.r)
        assert x.m > 32*q**3*(x.C+1)*x.r
        assert x.m >= max(4,x.E+32)
        assert x.T_exponent >= (q+32)**4
        assert x.B_factor == 64*q*q
        try:
            x.materialize()
        except ValueError:
            pass
        else:
            raise AssertionError('Expected huge bounds')
        print(f'q={q}, h={h}, K={K}: m={x.m}; T=2^{x.T_exponent}; '
              f'D=floor(2^{x.D_numerator_exponent}/{q}); B={x.B_factor}*2^{x.B_exponent}')
    # Exact toy Horner and lower comparison, not analytic data.
    assert horner([(Q(1),Q(0)),(Q(2),Q(3))],(Q(1,2),Q(-1))) == (Q(5,2),Q(2))
    assert lower((Q(1,2),Q(0)),4,8)
    assert not lower((Q(499,1000),Q(0)),4,8)
    M,v,k,S = stage_mesh(8,31,8,1,2,7)
    assert Q(7,2**v) <= Q(1,64)
    assert Q(2*M,S) <= Q(1,64)
    assert k >= max(v+526,550) and 2**(k+1) >= 16
    assert Q(4,8)-Q(7,2**v)-Q(2*M,S) >= Q(1,8)
    assert S % 4 == 0
    # Small demonstrator grid (not S*): candidate 7 fails an ordinal,
    # candidate 23 passes; nonprime 15 is rejected.
    grid = lambda: nodes(1,2,4)
    def toy(d,o,k):
        return [(Q(1,4) if d==7 and o==1 else Q(1), Q(0))]
    test = lambda d: pass_nodes(d,8,7,8,550,0,2,grid,toy)
    assert not test(7) and not test(15) and test(23)
    assert first_twist(31,test) == 23 and first_twist(22,test) == 0
    print('All exact arithmetic and synthetic-interface checks passed.')

if __name__ == '__main__':
    self_test()
