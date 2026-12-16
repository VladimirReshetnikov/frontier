"""Finite checks of the interval observer lemma. Standard Python 3.9+.

A bit at place i stands for the input variable P[i]. Thus every occurrence
is tested separately, which checks all input markings by additivity. Output
bits are separated by exact product, covering all accepting subsets at once.

The loop over ranks is explicit. Parallel tables pack the independent scans
for X and h into sparse dictionaries. They are for testing, not state bounds.
"""
from itertools import product
from random import Random


def relations(n):
    """All binary relations on n points, in path order."""
    size = 1 << (n * n)
    one = sum(1 << (i * (n + 1)) for i in range(n))

    def multiply(x, y):
        z = 0
        for i in range(n):
            for k in range(n):
                if x >> (i * n + k) & 1:
                    z |= ((y >> (k * n)) & ((1 << n) - 1)) << (i * n)
        return z

    return one, [[multiply(x, y) for y in range(size)] for x in range(size)]


def transformations(n):
    """All total functions on n points, in path order."""
    xs = list(product(range(n), repeat=n))
    index = {x: i for i, x in enumerate(xs)}
    mul = [[index[tuple(y[z] for z in x)] for y in xs] for x in xs]
    return index[tuple(range(n))], mul


def cyclic(n):
    return 0, [[(x + y) % n for y in range(n)] for x in range(n)]


def add(table, key, mask):
    table[key] = table.get(key, 0) | mask


class Monoid:
    def __init__(self, one, mul):
        self.one, self.mul = one, mul
        self.elts = range(len(mul))
        self.rank = [len(set(col)) for col in zip(*mul)]
        self.ranks = sorted(set(self.rank))
        self.hs = [[[] for _ in self.elts] for _ in self.elts]
        for h, x in product(self.elts, repeat=2):
            self.hs[x][mul[h][x]].append(h)
            assert mul[one][x] == mul[x][one] == x
            assert self.rank[mul[h][x]] <= min(self.rank[h], self.rank[x])
        for x, y in product(self.elts, repeat=2):
            if self.rank[mul[x][y]] == self.rank[y]:
                assert self.hs[mul[x][y]][y]

    def observe(self, word):
        n = len(word)
        mul, one, rank = self.mul, self.one, self.rank
        out = [{one: 1 << j} for j in range(n + 1)]  # Empty interval
        for r in self.ranks:
            # Pass 1. Mark a boundary after each shortest nonempty block
            # ranked at most r. Store the block product at its right cut.
            boundary = [None] * (n + 1)
            d = one
            for i, letter in enumerate(word):
                d = mul[d][letter]
                if rank[d] <= r:
                    boundary[i + 1] = d
                    d = one

            # Pass 2. The next boundary must lie strictly to the right.
            left = [None] * (n + 1)
            x = None
            for i in range(n - 1, -1, -1):
                if boundary[i + 1] is not None:
                    x = one
                if x is not None:
                    x = mul[word[i]][x]
                left[i] = x

            # Pass 3. T_prev and T collect start flags by guessed X.
            # Active[(X,h)] combines flags within the current stretch.
            T_prev, T, active = {}, {}, {}
            c, y = None, one
            for j in range(n + 1):
                d = boundary[j]
                if d is not None:
                    if rank[d] != r:
                        active, c = {}, None
                    else:
                        if c is None or rank[mul[c][d]] != r:
                            active, c = {}, d
                        else:
                            c = mul[c][d]
                        for h in self.hs[c][d]:
                            for x, mask in T_prev.items():
                                add(active, (x, h), mask)
                    T_prev, T, y = T, {}, one

                for x, mask in T_prev.items():
                    z = mul[x][y]
                    if rank[z] == r:
                        add(out[j], z, mask)

                for (x, h), mask in active.items():
                    z = mul[mul[mul[x][h]][c]][y]
                    if rank[z] == r:
                        add(out[j], z, mask)

                if left[j] is not None:
                    add(T, left[j], 1 << j)
                if j < n:
                    y = mul[y][word[j]]
        return out

    def check(self, word):
        target = [{} for _ in range(len(word) + 1)]
        for i in range(len(word) + 1):
            z = self.one
            add(target[i], z, 1 << i)
            for j in range(i + 1, len(word) + 1):
                z = self.mul[z][word[j - 1]]
                add(target[j], z, 1 << i)
        got = self.observe(word)
        assert target == got, (word, target, got)
        return (len(word) + 1) * (len(word) + 2) // 2


def main():
    rng = Random(20261216)
    total = pairs = 0
    tests = [
        ("All relations on 2 points", relations(2), 4),
        ("All transformations on 3 points", transformations(3), 3),
        ("Cyclic group of order 5", cyclic(5), 5),
    ]
    for title, data, limit in tests:
        m = Monoid(*data)
        count = 0
        for n in range(limit + 1):
            for w in product(m.elts, repeat=n):
                pairs += m.check(w)
                count += 1
        print(f"{title}: {count:,} words through length {limit}, ranks {m.ranks}")
        total += count
        for trial in range(500):
            n = rng.randint(6, 64)
            pool = rng.choices(m.elts, k=rng.randint(1, len(m.elts)))
            pairs += m.check(tuple(rng.choices(pool, k=n)))
            total += 1
    print(f"All {total:,} trials passed, covering {pairs:,} intervals.")


if __name__ == "__main__":
    main()
