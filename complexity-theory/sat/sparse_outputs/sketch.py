"""Reference implementation of interval training on a truth table.

Only the oracle is replaced by enumeration. The call that scores candidate
rows receives reconstructed low/high classes. All comparisons use integers.
"""
from itertools import combinations, product
from math import comb


def dot(a, b):
    return (a & b).bit_count() % 2


def moment(values, j):
    """jth binomial moment. This is the small-instance contraction oracle."""
    return sum(comb(x, j) for x in values)


def invert(values, bound):
    # Valid for histograms supported in [0,bound]. No promise is needed
    # for an empty list. Use exact integer arithmetic.
    m = [moment(values, i) for i in range(bound+1)]
    return [sum((-1)**(j-h)*comb(j, h)*m[j] for j in range(h, bound+1))
            for h in range(bound+1)]


def candidates(size, k):
    # Zero padding allows any cardinality up to the number of draws.
    t = 2*((size+8*k-1)//(8*k))
    for r in range(t+1):
        for c in combinations(range(size), r):
            yield sum(1 << i for i in c)


def train(words, k, low, high, b, width):
    """Greedy proof algorithm, stopping as soon as the potential is below 1."""
    rows = []
    poss = tuple(candidates(width, k))
    u = [0]*len(words)
    assert len(words) <= 2**b
    for t in range(320*(b+1)+1):
        # Common denominator 5^t*4^t*30^t*29^t.
        a = [5**i * 4**(t-i) * 5**t * 29**(2*t) for i in range(t+1)]
        c = [4**i * 5**(t-i) * 4**t * 30**(2*t) for i in range(t+1)]
        den = (5*4*30*29)**t
        old = sum(a[u[i]] for i in low)+sum(c[u[i]] for i in high)
        if old < den:
            ok = [a[i] <= den for i in u]
            assert all(ok[i] for i in low) and not any(ok[i] for i in high)
            return rows, ok
        # Next weights have common denominator 4*30*5*29 times the old one.
        def score(mask):
            return (sum(a[u[i]]*(4+dot(mask, words[i]))*29*5*29 for i in low)
                    + sum(c[u[i]]*(5-dot(mask, words[i]))*30*4*30 for i in high))
        val, row = min((score(mask), mask) for mask in poss)
        assert val*320 <= 319*old*4*30*5*29
        rows.append(row)
        u = [v+dot(w, row) for v,w in zip(u, words)]
    raise AssertionError("proved bound exceeded")


def run(words, length, k, b):
    assert k >= 1 and length > 0 and all(w < 1 << length for w in words)
    # Store the exact small levels for testing. The algorithm in the paper
    # stores rows only and evaluates signed products for intersections.
    universe = set(range(len(words)))
    zero = [universe]+[set() for _ in range(k)]
    levels = {(i,i):zero for i in range(length+1)}
    sketches = {}
    for width in range(1, length+1):
        for s in range(length-width+1):
            e = s+width
            pieces = [(w >> s) & ((1 << width)-1) for w in words]
            if width <= 2*k:
                ok = [True]*len(words)
                rows = []
            else:
                mid = s+width//2
                low = set()
                for a in range(k+1):
                    for c in range(k-a+1):
                        low.update(levels[s,mid][a] & levels[mid,e][c])
                gap = set()
                for p in range(s,e):
                    ones = {i for i,w in enumerate(words) if (w>>p)&1}
                    for c in range(1,k+1):
                        add = levels[s,p][k-1] & ones & levels[p+1,e][c]
                        assert not gap.intersection(add)
                        gap.update(add)
                high = universe-low-gap
                assert low == {i for i,w in enumerate(pieces) if w.bit_count()<=k}
                assert high == {i for i,w in enumerate(pieces) if w.bit_count()>2*k}
                rows, ok = train(pieces,k,low,high,b,width)
            sketches[s,e] = rows
            A = [w.bit_count() for i,w in enumerate(pieces) if ok[i]]
            assert all(r <= 2*k for r in A)
            hist = invert(A, 2*k)
            levels[s,e] = [{i for i,w in enumerate(pieces)
                            if ok[i] and w.bit_count()==j} for j in range(k+1)]
            assert hist[:k+1] == [len(x) for x in levels[s,e]]
            assert hist[:k+1] == [sum(w.bit_count()==j for w in pieces)
                                  for j in range(k+1)]
    return [len(x) for x in levels[0,length]], sketches


if __name__ == "__main__":
    for b, n, k in [(3, 10, 1), (3, 17, 2), (4, 12, 3)]:
        mask = (1 << n)-1
        words = [0,1,mask,2**k-1,2**(2*k)-1,2**(2*k+1)-1]
        words += [((u*713+31) ^ (u << 4)) & mask for u in range(2**b-6)]
        hist, table = run(words, n, k, b)
        print(f"b={b} m={n} K={k}: {len(table)} intervals, max "
              f"{max(map(len,table.values()))} rows, histogram {hist}")

