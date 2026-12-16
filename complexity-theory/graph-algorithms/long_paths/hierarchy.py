"""Tiny tree-of-hosts check of the first-witness invariant.

Use arbitrary binary partitions of ordered edges. The boundary of a part is
all vertices touched on both sides, plus any terminals in the part. Each
node uses the rank reduction, followed by all exterior matching queries.
No fast contraction or size estimates are used in this test.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from random import Random
from detour import graph, paths
from ports import match_of_forest, cut_vector, components, matchings


def tree_test(n, edges, s, t, rng, stats):
    m = len(edges)
    ids = {e: 1 << (m-i-1) for i, e in enumerate(edges)}
    all_bits = (1 << m)-1
    G = graph(n, edges)
    targets = {}
    for path in paths(G, s, t):
        mask = sum(ids[tuple(sorted(e))] for e in zip(path, path[1:]))
        targets[len(path)-1] = min(mask, targets.get(len(path)-1, all_bits))

    def vertices(mask):
        return {v for e in edges if mask & ids[e] for v in e}

    def call(item_ids):
        host = sum(item_ids)
        border = vertices(host) & (vertices(all_bits ^ host) | {s, t})
        if len(item_ids) == 1:
            available = [0, host]
        else:
            j = rng.randint(1, len(item_ids)-1)
            left = call(item_ids[:j])
            right = call(item_ids[j:])
            available = sorted(a | b for a, b in product(left, right))
        stats["nodes"] += 1
        groups = defaultdict(list)
        for mask in available:
            if not mask:
                continue
            f = match_of_forest([e for e in edges if mask & ids[e]])
            if f is None:
                continue
            deg, pairs = f
            if not all(x in border for pair in pairs for x in pair):
                continue
            profile = tuple((v, d) for v, d in deg if v in border)
            groups[mask.bit_count(), profile].append((mask, pairs))
        kept = {0}
        for (_, profile), rows in groups.items():
            independent = []
            basis = {}
            for mask, pairs in rows:
                val = cut_vector(pairs)
                while val:
                    p = val.bit_length()-1
                    if p in basis:
                        val ^= basis[p]
                    else:
                        basis[p] = val
                        independent.append((mask, pairs))
                        break
            ends = tuple(v for v, d in profile if d == 1)
            stats["rank_discards"] += len(rows)-len(independent)
            winners = set()
            for outside in matchings(ends):
                stats["tests"] += 1
                for mask, pairs in independent:
                    if len(components(pairs, outside)) == 1:
                        winners.add(mask)
                        break
            stats["query_discards"] += len(independent)-len(winners)
            kept.update(winners)
        for mask in targets.values():
            assert mask & host in kept, (mask, host, kept)
            stats["restrictions"] += 1
        return kept

    order = list(ids.values())
    rng.shuffle(order)
    surviving = call(order) if order else {0}
    assert surviving == {0, *targets.values()}


if __name__ == "__main__":
    counts = Counter()
    seeds = Random(3604)
    for _ in range(420):
        n = seeds.randrange(5, 9)
        ee = list(combinations(range(n), 2))
        seeds.shuffle(ee)
        ee = ee[:seeds.randint(n-1, min(14, len(ee)))]
        s, t = seeds.sample(range(n), 2)
        tree_test(n, ee, s, t, seeds, counts)
        counts["instances"] += 1
    for k, v in sorted(counts.items()):
        print(k, v)
