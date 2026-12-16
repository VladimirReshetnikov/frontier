#!/usr/bin/env python3
"""Small exact checks for the fermion crossing. Python 3.10+, no dependencies.

Construct matrix elements of the fields from exterior products. Check both
orders of the commutator for all intermediate shifts, then restrict the
unimodular pairing to the desired labels. Identities use integers. Ranks
are computed separately over each field specified below.
"""
if not __debug__:
    raise RuntimeError("Run the finite checks with assertions enabled.")

from functools import cache
from itertools import combinations, permutations
from math import comb

def sign(n):
    return 1 - 2*(n % 2)


def energy(state):
    assert len(state) % 2 == 0
    return sum(state) + len(state)//2


def states(cap):
    """All finite subsets with integral energy at most cap."""
    def extend(start, left, state):
        if len(state) % 2 == 0:
            yield state
        for i in range(start, (left+1)//2):
            yield from extend(i+1, left-2*i-1, state+(i,))
    return tuple(sorted(extend(0, 2*cap, ()), key=lambda x: (energy(x),x)))


def choose(n, k):
    if k < 0:
        return 0
    return comb(n,k) if n >= 0 else sign(k)*comb(k-1-n,k)


@cache
def signed_permutations(m):
    return tuple((p,sign(sum(p[i]>p[j] for i,j in combinations(range(m),2))))
                 for p in permutations(range(m)))


@cache
def det(rows):
    total = 0
    for p, parity in signed_permutations(len(rows)):
        v = parity
        for row, i in zip(rows,p):
            v *= row[i]
            if not v:
                break
        total += v
    return total


@cache
def field(I, out, inp):
    """[out] Y_I(1) inp. For fixed states only one power of z occurs.

    Choose the spectator modes left in place. All remaining modes are
    annihilated or created, possibly with the same index in the two lists.
    Sorting the normal product into increasing creations followed by
    increasing deletions sums all assignments with a determinant sign.
    """
    b, a = set(inp), set(out)
    rest, rem = divmod(len(b)+len(a)-len(I), 2)
    if rem or rest < 0 or rest > len(a & b):
        return 0
    ans = 0
    for keep in combinations(sorted(a & b), rest):
        C = sorted(a.difference(keep))
        D = sorted(b.difference(keep))
        indices = C + [-j-1 for j in D]
        v = det(tuple(tuple(choose(k, i) for k in indices) for i in I))
        if not v:
            continue
        # Apply the signed deletions first and the exterior products last.
        current = set(inp)
        for j in reversed(D):
            v *= sign(sum(i < j for i in current))
            current.remove(j)
        for j in reversed(C):
            v *= sign(sum(i < j for i in current))
            current.add(j)
        assert current == a
        ans += v
    return ans


def pairing(I, J):
    if len(I) != len(J):
        return 0
    return sign(comb(len(I),2)+sum(I))*det(
        tuple(tuple(choose(i+j, i) for j in J) for i in I))


def inverse_pascal(I, J):
    if len(I) != len(J):
        return 0
    return sign(sum(I)-sum(J))*det(
        tuple(tuple(choose(i, j) for j in J) for i in I))


def rank(mat, p):
    pivots = {}
    for row in mat:
        row = [x % p for x in row]
        for j in range(len(row)):
            if not row[j]:
                continue
            if j in pivots:
                row = [(x-row[j]*y) % p for x,y in zip(row,pivots[j])]
            else:
                z = pow(row[j],-1,p)
                pivots[j] = [(x*z) % p for x in row]
                break
    return len(pivots)


def check(h, e, width):
    Iset = states(h)[1:]
    Jset = tuple(J for J in Iset if energy(J) == h)
    S = states(e)
    assert Jset
    H = h+e
    T = states(2*H)
    # C = diag(sign) P P^t on the whole energy downset, separately by size.
    # Only the indicated rows of its inverse are needed.
    V = {(I,J):inverse_pascal(I,J) for I in Iset for J in Iset}
    W = {(X,I):sign(comb(len(I),2)+sum(I))*sum(V[K,X]*V[K,I] for K in Iset)
         for X in Jset for I in Iset}
    for X in Jset:
        for J in Jset:
            assert sum(W[X,I]*pairing(I,J) for I in Iset) == int(X==J)

    # Store only intermediate energies at which the two fields both act.
    def products(I,J,a,b):
        by_energy = {}
        for tau in T:
            v = field(I,a,tau)*field(J,tau,b)
            if v:
                t = energy(tau)
                by_energy[t] = by_energy.get(t,0) + v
        return tuple(by_energy.items())

    xy = tuple((X,a) for X in Jset for a in S)
    keys = [(I,J,a,b) for I in Iset for J in Jset for a in S for b in S]
    forward = {k:products(*k) for k in keys}
    backward = {(I,J,a,b):products(J,I,a,b) for I,J,a,b in keys}
    start = -H-1
    edges = list(range(start,H,width))+[H]
    if edges[-2] == H:
        edges.pop()
    zero = {(X,J,a,b):0 for X,a in xy for J,b in xy}
    last, total = zero.copy(), zero.copy()
    logs = {p:[] for p in (2,3,1000003)}
    for s in range(start,H+1):
        A = {}
        for k in keys:
            I,J,a,b = k
            L = energy(I)+h-1
            # [z^(-1-s) w^(s+E_a-E_b)] in (z-w)^L times both orders.
            right = h+energy(a)+s
            left = h-energy(b)+s
            A[k] = sum(sign(right-t)*choose(L,right-t)*v for t,v in forward[k])
            B = -sum(sign(left+t)*choose(L,left+t)*v for t,v in backward[k])
            assert A[k]+B == pairing(I,J)*int(a==b), (h,e,k,s,A[k],B)

        if s not in edges:
            continue
        now = {k:sum(W[X,I]*A[I,J,a,b] for I in Iset)
               for k in zero for X,J,a,b in (k,)}
        if s == start:
            assert now == zero
            continue
        delta = {k:now[k]-last[k] for k in zero}
        for k in zero:
            total[k] += delta[k]
        previous = edges[edges.index(s)-1]
        row_bound = sum(energy(t) <= H+s for t in T)
        col_bound = sum(energy(t) <= H-1-previous for t in T)
        for p in logs:
            r = rank(([delta[X,J,a,b] for J,b in xy] for X,a in xy),p)
            c = rank(([delta[X,J,a,b] for J,a in xy] for X,b in xy),p)
            assert r <= row_bound and c <= col_bound
            logs[p].append((r,c))
        last = now
    assert all(v == int(X == J and a == b) for (X,J,a,b),v in total.items())
    print(f'h={h} e={e} labels={len(Jset)}x{len(S)} stride={width} '
          f'shifts={2*H+2} integer checks={len(keys)*(2*H+2)}')
    print('  endpoints',edges)
    for p,values in logs.items():
        print(f'  p={p} ranks',values)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O so the checks execute.')
    for args in [(4,3,1),(6,3,3),(8,4,4)]:
        check(*args)
    print('All crossing checks passed.')
