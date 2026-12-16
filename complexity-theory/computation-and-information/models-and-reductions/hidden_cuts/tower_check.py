"""Finite checks of the address and path predicates. Run python3 tower_check.py.

Each entry opening is represented by its position within the current field.
Thus a challenge mark (j,side,i) means entry i of field side of comparison j.
We enumerate valid choices. Wrong or misplaced marks fail the local guard
and cannot witness an existential, so one need not enumerate every invalid
bit track. This checks the semantics, not a compilation to an automaton.
"""
from functools import lru_cache
from itertools import product, combinations
from random import Random

# U0 consists of n-bit words. At the next rank a number is a truth table
# in little-endian address order. Values stored in entries are ordinary bits.
def size(n, k):
    return 2**n if k == 0 else 2**size(n, k-1)


@lru_cache(None)
def address(n, k, x):
    assert 0 <= x < size(n, k)
    if not k:
        return format(x, "0%db" % n)
    return tuple(((x >> i) & 1, address(n, k-1, i))
                 for i in range(size(n, k-1)))


def challenge(pairs, marks):
    """Apply the two-opening guard and return the two selected subaddresses."""
    if len(marks) != 2:
        return None
    (j, side, i), (jj, other, ii) = sorted(marks)
    if j != jj or (side, other) != (0, 1) or not 0 <= j < len(pairs):
        return None
    x, y = pairs[j]
    if not (0 <= i < len(x) and 0 <= ii < len(y)):
        return None
    b, a = x[i]
    c, d = y[ii]
    return (a, d) if b != c else None


@lru_cache(maxsize=8192)
def equal(k, x, y):
    return all_equal(k, ((x, y),))


def all_equal(k, pairs):
    """No successful challenge anywhere, with ordinary string equality at 0."""
    if not k:
        return all(x == y for x, y in pairs)
    for j, (x, y) in enumerate(pairs):
        for i, ii in product(range(len(x)), range(len(y))):
            chosen = challenge(pairs, ((j, 0, i), (j, 1, ii)))
            if chosen is not None and equal(k-1, *chosen):
                return False
    return True


def chosen_edges(layers, marks):
    """Each edge opening has one possible mark; demand one per layer."""
    if len(marks) != len(layers):
        return None
    result = []
    for j, (layer, (jj, i)) in enumerate(zip(layers, sorted(marks))):
        if j != jj or not 0 <= i < len(layer):
            return None
        result.append(layer[i])
    return result


def marked_live(n, k, layers):
    encoded = [[(address(n, k-1, x), address(n, k-1, y))
                for x, y in layer] for layer in layers]
    for selection in product(*(range(len(layer)) for layer in encoded)):
        edges = chosen_edges(encoded, tuple(enumerate(selection)))
        assert edges is not None
        joins = tuple((e[1], f[0]) for e, f in zip(edges, edges[1:]))
        if all_equal(k-1, joins):
            return True
    return False


def live(n, k, layers):
    reachable = set(range(size(n, k-1)))
    for layer in layers:
        reachable = {y for x, y in layer if x in reachable}
    return bool(reachable)


def guards():
    # Exhaust every subset of eight openings in two adjacent comparisons.
    a, b = (address(1, 1, x) for x in (0, 3))
    pairs = ((a, b), (b, a))
    locs = tuple(product(range(2), repeat=3))
    good = [p for r in range(9) for p in combinations(locs, r)
            if challenge(pairs, p) is not None]
    assert len(good) == 8
    assert all(p[0][0] == p[1][0] and p[0][1] != p[1][1] for p in good)
    assert challenge(((a, a),), ((0, 0, 0), (0, 1, 1))) is None
    assert challenge(pairs, ((0, 0, 9), (0, 1, 0))) is None
    layers = (("a", "b"), ("c",), ("d", "e"))
    locs = tuple((j, i) for j, layer in enumerate(layers) for i in range(len(layer)))
    good = [chosen_edges(layers, p) for r in range(6) for p in combinations(locs, r)]
    assert sorted(tuple(p) for p in good if p is not None) == sorted(product(*layers))
    print("Guards passed (256 challenge masks, 32 edge masks, extra invalid cases).")


def main():
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    rng = Random(73091)
    guards()
    for n, k in [(1, 1), (1, 2), (2, 1), (1, 3)]:
        m = size(n, k)
        if m <= 16:
            tests = list(product(range(m), repeat=2))
        else:
            tests = []
            for _ in range(128):
                x = rng.randrange(m)
                tests += [(x, x), (x, x ^ (1 << rng.randrange(size(n, k-1)))),
                          (x, rng.randrange(m))]
        for x, y in tests:
            assert equal(k, address(n, k, x), address(n, k, y)) == (x == y)
        print("n=%d k=%d address pairs=%d" % (n, k, len(tests)))

    universe = tuple(product(range(2), repeat=2))
    rels = [p for r in range(5) for p in combinations(universe, r)]
    count = 0
    for length in range(4):
        for layers in product(rels, repeat=length):
            assert marked_live(1, 1, layers) == live(1, 1, layers)
            count += 1
    print("n=1 k=1 all relation words of length 0..3:", count)
    for n, k in [(2, 1), (1, 2), (1, 3)]:
        m = size(n, k-1)
        pool = tuple(product(range(m), repeat=2))
        for trial in range(500):
            length = rng.randrange(1, 6)
            layers = [rng.sample(pool, rng.randrange(5)) for _ in range(length)]
            if trial % 2:
                path = [rng.randrange(m) for _ in range(length+1)]
                for layer, edge in zip(layers, zip(path, path[1:])):
                    layer.append(edge)  # duplicate edge listings are allowed
            assert marked_live(n, k, layers) == live(n, k, layers)
        print("n=%d k=%d sampled relation words=500" % (n, k))
    print("All finite address and path checks passed.")


if __name__ == "__main__":
    main()
