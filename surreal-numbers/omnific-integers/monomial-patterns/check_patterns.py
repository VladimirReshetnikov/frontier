"""Finite checks for 'Ramsey patterns on the omnific integers'.

Run with Python 3.10 or later.  No packages or network access are required.
"""
from itertools import combinations, permutations, product


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def shift(x, i, j):
    """Return x + e_i - e_j."""
    y = list(x)
    y[i] += 1
    y[j] -= 1
    return tuple(y)


def witness():
    """Enumerate a finite subset of the five-dimensional affine lattice."""
    sites = range(5)
    points = set()
    for h, j in product(sites, repeat=2):
        center = [0] * 5
        center[h] -= 1
        center[j] += 2
        points.add(tuple(center))
        for i in sites:
            if i != j:
                points.add(shift(center, i, j))
        for i, k in permutations(sites, 2):
            if i != j and k != j:
                points.add(shift(center, i, k))

    # Generate edges by geometry alone, without using the triangle proof.
    ids = {x: i for i, x in enumerate(sorted(points))}
    edges = set()
    for x in ids:
        for i, j in combinations(sites, 2):
            a, b = shift(x, i, j), shift(x, j, i)
            if a in ids and b in ids:
                edges.add(tuple(sorted((ids[a], ids[x], ids[b]))))
    return ids, sorted(edges)


def two_colorable(edges, colors):
    """Exact branching with forced opposites on partly colored triples."""
    colors = colors.copy()
    while True:
        added = False
        scores = {}
        for edge in edges:
            used = {colors[i] for i in edge if i in colors}
            if len(used) == 2:
                continue
            left = [i for i in edge if i not in colors]
            if not left:
                return False
            if len(left) == 1:
                colors[left[0]] = 1 - next(iter(used))
                added = True
            else:
                for i in left:
                    scores[i] = scores.get(i, 0) + (10 if used else 1)
        if not added:
            break
    if not scores:
        return True
    i = max(scores, key=scores.get)
    return any(two_colorable(edges, colors | {i: c}) for c in (0, 1))


def check_rank():
    ids, edges = witness()
    require(not two_colorable(edges, {}), "five-site witness admits two colors")
    print(f"Five sites: {len(ids)} points, {len(edges)} triples, no two-coloring")

    for n, m in ((4, 4), (5, 3)):
        def color(x):
            if n == 4:
                return (sum(i * u for i, u in enumerate(x)) % 4) // 2
            return sum(u * u for u in x) % 3

        for x in product(range(m), repeat=n):
            for i, j in combinations(range(n), 2):
                a, b = shift(x, i, j), shift(x, j, i)
                require(len({color(a), color(x), color(b)}) > 1, "bad coloring")
        print(f"{n} sites: all {m**n} residue vectors pass")


def check_padding():
    def place(width, letters):
        for positions in combinations(range(width), len(letters)):
            row = [0] * width
            for j, x in zip(positions, letters):
                row[j] = x
            yield tuple(row)

    word = (1, 2, 1, 1)
    rows = []
    for pos in (0, 2, 3):
        for left in place(3, word[:pos]):
            for right in place(4, word[pos + 1:]):
                rows.append(left + right)
                padded = left + (1,) + right
                require(tuple(x for x in padded if x) == word, "bad reading")
    require(len(set(rows)) == 17, "wrong row count")
    require(all(sum(x*x for x in row) == 6 for row in rows), "norm mismatch")

    # Their differences force a constant translation via the norm equations.
    # Verify each neighboring pair of coordinates has a witness.
    for i in range(6):
        require(any(row[:i] + (row[i+1], row[i]) + row[i+2:] in rows
                    for row in rows if row[i] != row[i+1]),
                f"missing comparison at {i}")
    count = 0
    for s in (-2, -1, 0):
        for order in permutations(range(7)):
            words = {tuple(row[j] + s for j in order if row[j] + s)
                     for row in rows}
            require(len(words) > 1, "unpadded solution")
            count += 1
    print(f"Padding: one column works, {count} unpadded trials ruled out")


def check_recognition():
    """Check calibration orders and build complete positive witnesses."""
    target = (1, 2, 1, 2, 1)
    a, b = target + (0,), (0,) + target
    orders = 0
    for order in permutations(range(6)):
        aw = tuple(a[j] for j in order if a[j])
        bw = tuple(b[j] for j in order if b[j])
        if aw == bw:
            require(aw == target, "unexpected calibration word")
            orders += 1
    require(orders == 8, "unexpected calibration order count")

    def check_graph(edges, colors):
        # Column numbers start at zero. Duplicate j has index j + n.
        n = 6 + 5 + len(edges)
        rows = [dict(enumerate(a)), dict(enumerate(b))]
        gaps = [[6 + v for v in range(5) if colors[v] == c] for c in range(3)]
        for j, (v, w) in enumerate(edges, start=11):
            gaps[3 - colors[v] - colors[w]].append(j)
            rows.append({1: 2, 3: 2, 6 + v: 1, 6 + w: 1, j: 1})
        core = [0, *gaps[0], 1, 2, *gaps[1], 3, 4, 5, *gaps[2]]
        primary = [h for j in core for h in (j, j + n)]
        before, after = [], []
        fresh = 2 * n
        for j, value in product(range(n), (1, 2)):
            cut = target.index(value)
            support = list(range(fresh, fresh + 4))
            before.extend(support[:cut])
            after.extend(support[cut:])
            rest = dict(zip(support, target[:cut] + target[cut + 1:]))
            fresh += 4
            for column in (j, j + n):
                rows.append(rest | {column: value})
        order = before + primary + after
        require(sorted(order) == list(range(fresh)), "bad site permutation")
        rank = {v: i for i, v in enumerate(order)}
        for row in rows:
            word = tuple(row[j] for j in sorted(row, key=rank.get) if row[j])
            require(word == target, "reading failed")

    pairs = list(combinations(range(5), 2))
    valid = 0
    for mask in range(1 << len(pairs)):
        edges = [e for j, e in enumerate(pairs) if mask >> j & 1]
        for colors in product(range(3), repeat=5):
            if all(colors[v] != colors[w] for v, w in edges):
                check_graph(edges, colors)
                valid += 1
                break
    print(f"Recognition: {orders} calibration orders, {valid} positive graph witnesses")


if __name__ == "__main__":
    check_rank()
    check_padding()
    check_recognition()
