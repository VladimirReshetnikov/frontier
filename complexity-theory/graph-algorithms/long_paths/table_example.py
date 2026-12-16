"""An explicit contraction of the worked example in the paper.

Each port carries one direction bit and one mark bit. The support is
already fixed, so no subset ranks are needed in this example.
"""
from itertools import product
from collections import Counter
from ports import local_sign, shuffle_parity, cut_vector

# s,t,u,v correspond to 0,1,2,3. Nodes are connector, light, fixed heavy.
root = (((0, 0), (0, 1)),)
fixed = (((2, 2), (2, 3)),)
opts = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
light = [tuple(((1, x), (1, y)) for x, y in m) for m in opts]
ports = [(0, 0), (0, 1), (1, 0), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3)]
bins = (1, 0, 0, 1)
right = [tuple(tuple(p for p in ports if p[1] == v)
               for v in range(4) if bins[v] == j) for j in range(2)]
lo = {p: (p[0], bins[p[1]], p[1]) for p in ports}
ro = {p: (bins[p[1]], p[0], p[1]) for p in ports}


def entry(pairs, labels, left):
    """Return a local sign, zero if the local assignment violates a constraint."""
    pairs_marked = []
    for u, v in pairs:
        first, second = labels[u], labels[v]  # mark is bit 1, direction is bit 0
        if first ^ second != 1:
            return 0
        if first & 2:
            pairs_marked.append((u, v) if (first & 1) == (0 if left else 1) else (v, u))
    return local_sign(pairs_marked, lo if left else ro)


def evaluate(limit=3):
    # The connector is unmarked and directed s to t. Enumerate all other ports.
    grouped = Counter()
    for rest in product(range(4), repeat=6):
        labels = dict(zip(ports, (0, 1)+rest))
        value = (entry(root, labels, True) * entry(fixed, labels, True)
                 * sum(entry(m, labels, True) for m in light[:limit]))
        if value == 0:
            continue
        for check in right:
            value *= entry(check, labels, False)
        if value == 0:
            continue
        count = [Counter(), Counter()]
        for (i, v), x in labels.items():
            if x & 2:
                count[x & 1][i, bins[v]] += 1
        m = sum(count[0].values())
        value *= (-1)**(m+sum(shuffle_parity(z) for z in count))
        grouped[m] += value
    return dict(sorted(grouped.items()))


if __name__ == "__main__":
    # Each cut row has a distinct nontrivial cut and the common trivial cut.
    a, b, c = map(cut_vector, opts)
    assert (a, b, c) == (9, 33, 65)
    print("cut rows as bit masks:", a, b, c)
    for limit in (3, 2, 1):
        result = evaluate(limit)
        assert result == {0: 1+limit, 2: -2}
        print("enabled options:", limit, "signed sums by marked inputs:", result,
              "connected tuples:", sum(result.values()))
