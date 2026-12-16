"""Exact conditional-expectation updates with arbitrary interleaving.

Run this module to compare every candidate with literal recomputation.
Each input matching is a sequence of (left, right) endpoint pairs.
The order consists of (side, endpoint) pairs with side 0 or 1.
"""
from collections import defaultdict
from fractions import Fraction
from random import Random


class _Table:
    def __init__(self, n, threshold, q, eta):
        self.t = 1 + Fraction(1, eta)
        self.u = 1 + Fraction(1, eta*q)
        self.z = 1 + Fraction(1, eta*q*q)
        self.scale = self.z**n / self.t**threshold
        self.activity = [{}, {}]
        self.total = [q, q]
        self.excess = [{}, {}]
        self.entries = [defaultdict(dict), defaultdict(dict)]

    def update_activity(self, side, label, multiplier):
        other = 1-side
        old = self.activity[side].get(label, 1)
        new = old*multiplier
        self.activity[side][label] = new
        self.total[side] += new-old
        for b, value in self.entries[side].get(label, {}).items():
            e = self.excess[other]
            e[b] = e.get(b, 0)+(new-old)*(value-1)

    def score(self, side, fixed, costs):
        x, y = self.activity[side], self.activity[1-side]
        if fixed is None:
            factor = self.scale / self.z * (self.u-1)
            for a in range(len(costs)):
                costs[a] += factor*x.get(a, 1)*(
                    self.total[1-side] + self.excess[side].get(a, 0))
        else:
            factor = self.scale * (y[fixed]/self.u) * (self.t-1)
            column = self.entries[1-side].get(fixed, {})
            for a in range(len(costs)):
                costs[a] += factor*x.get(a, 1)*column.get(a, 1)

    def accept(self, side, fixed, a):
        if fixed is None:
            self.scale /= self.z
            self.update_activity(side, a, self.u)
            return
        b = fixed
        r = 1-side
        self.update_activity(r, b, 1/self.u)
        old = self.entries[side][a].get(b, 1)
        self.entries[side][a][b] = self.entries[r][b][a] = old*self.t
        change = old*(self.t-1)
        self.excess[side][a] = self.excess[side].get(a, 0)+change*self.activity[r].get(b, 1)
        self.excess[r][b] = self.excess[r].get(b, 0)+change*self.activity[side].get(a, 1)


def label(matchings, thresholds, q, eta, order, check=None):
    """Return the least-minimum labels and selected potentials in order.

    Pass a checker callable receiving (previous_labels, vertex, scores)
    to inspect each decision. Endpoint identifiers must be hashable.
    """
    if not (q >= 1 and eta >= 1 and len(matchings) == len(thresholds)):
        raise ValueError("Invalid parameters")
    graph = defaultdict(list)
    tables = []
    for matching, h in zip(matchings, thresholds):
        if h < 0 or not matching:
            raise ValueError("Use nonempty matchings and nonnegative thresholds")
        table = _Table(len(matching), h, q, eta)
        tables.append(table)
        seen = set()
        for left, right in matching:
            for s, v, w in ((0,left,right), (1,right,left)):
                if (s,v) in seen:
                    raise ValueError("Repeated endpoint within a matching")
                seen.add((s,v))
                graph[s,v].append((table, (1-s,w)))
    order = tuple(order)
    if len(order) != len(graph) or set(order) != set(graph):
        raise ValueError("List every incident vertex exactly once")
    total = sum(t.scale*q*q for t in tables)
    labels, trace = {}, []
    for v in order:
        delta = [Fraction(0)]*q
        for t, w in graph[v]:
            t.score(v[0], labels.get(w), delta)
        base = total - sum(delta)/q
        if check:
            check(labels, v, [base+d for d in delta])
        a = min(range(q), key=delta.__getitem__)
        for t, w in graph[v]:
            t.accept(v[0], labels.get(w), a)
        total = base+delta[a]
        labels[v] = a
        trace.append(total)
    return labels, trace


def self_test():
    """Compare with a product rebuilt for every cell and candidate."""
    rng = Random(14403)
    decisions = 0
    for _ in range(100):
        q = rng.randint(1, 4)
        eta = rng.randint(1, 5)
        ms = [list(zip(rng.sample(range(5), n), rng.sample(range(5), n)))
              for n in (rng.randint(1, 5) for _ in range(rng.randint(1, 4)))]
        thresholds = [rng.randrange(6) for m in ms]
        order = sorted({v for m in ms for edge in m for v in enumerate(edge)})
        rng.shuffle(order)

        def literal(labels, vertex, scores):
            nonlocal decisions
            for c, actual in enumerate(scores):
                fixed = {**labels, vertex:c}

                def p(s, v, a):
                    return int(fixed[s,v] == a) if (s,v) in fixed else Fraction(1,q)

                wanted = Fraction(0)
                for m, h in zip(ms, thresholds):
                    for a in range(q):
                        for b in range(q):
                            value = Fraction(eta, eta+1)**h
                            for u, v in m:
                                value *= 1+Fraction(1,eta)*p(0,u,a)*p(1,v,b)
                            wanted += value
                if wanted != actual:
                    raise ArithmeticError((wanted, actual))
            decisions += 1

        label(ms, thresholds, q, eta, order, literal)
    print("Verified", decisions, "decisions on 100 interleaved orders")


if __name__ == "__main__":
    self_test()
