#!/usr/bin/env python3
"""Finite, independent checks for binary star and the two-way comparison gadget.

Uses the Python 3 standard library. Run with assertions enabled.
Port labels, coordinate indices and alphabet ranks are numbered from zero.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb
from random import Random
import re


def labels(r):
    def key(pair):
        x, y = pair
        return tuple(t for a, b in zip(y, x) for t in (a, -b)) + (y[-1],)
    letters = list(range(2*r))
    ans = sorted(product(combinations(letters, r), combinations(letters, r+1)),
                 key=key)
    assert len(ans) == comb(2*r, r)*comb(2*r, r+1)
    return ans


def triangular(f, g):
    x, y = f
    u, v = g
    left = dict(zip((-1,)+x, y))
    right = dict(zip(v, u+(-2,)))
    z = -1
    seen = set()
    while z in left and left[z] in right:
        assert z not in seen
        seen.add(z)
        z = right[left[z]]
    return z == -2


def label_tests():
    for r in range(1, 4):
        family = labels(r)
        for i, f in enumerate(family):
            for j, g in enumerate(family):
                yes = triangular(f, g)
                assert not yes or i >= j
                assert i != j or yes
        print('triangular comparisons r=%d: %d pairs' % (r, len(family)**2))


def codes(k, n):
    all_codes = list(product(range(n), repeat=k))
    layer = Counter(map(sum, all_codes)).most_common(1)[0][0]
    result = [c for c in all_codes if sum(c) == layer]
    assert len(result)*(k*(n-1)+1) >= n**k
    seen = {result[0]}
    todo = list(seen)
    while todo:
        c = todo.pop()
        for d in result:
            if d not in seen and sum(a != b for a, b in zip(c, d)) == 2:
                seen.add(d)
                todo.append(d)
    assert seen == set(result)
    return result


def extend(n, pairs):
    """Complete a partial bijection by matching the unused ports in order."""
    d = dict(pairs)
    assert len(d) == len(set(d.values()))
    free = iter(sorted(set(range(n))-set(d.values())))
    ans = tuple(d[i] if i in d else next(free) for i in range(n))
    assert sorted(ans) == list(range(n))
    return ans


def inverse(p):
    r = [0]*len(p)
    for i, j in enumerate(p):
        r[j] = i
    return tuple(r)


def mul(f, g):
    return tuple(g[i] for i in f)


def cat(a, b):
    return tuple(mul(f, g) for f, g in zip(a, b))


def inv(a):
    return tuple(map(inverse, a))


START, END, MID = 'aab', 'aaab', 'aaaab'
# Internal tags must occur in matched END START pairs. One MID is required.
half = r'(?:b|ab|aaabaab)*'
grammar = re.compile(START + half + MID + half + END)


class Ports:
    def __init__(self, k, r):
        self.k, self.r = k, r
        self.fam = labels(r)
        self.h = 2*r*(k+2)
        self.p = self.h + 1
        self.q = (self.h + k + 1) | 1
        self.I = (tuple(range(self.p)), tuple(range(self.q)))
        x, y = self.I
        self.act = {'a': (x[1:]+x[:1], (1, 0)+y[2:]),
                    'b': ((1, 0)+x[2:], y[1:]+y[:1])}
        # c_i (i=1,...,k) is the negative port h+i-1.
        # The last one accepts at the left marker. START is a formal -1.
        self.left, self.right = {}, {}
        for i in range(k):
            li = 2*r*i
            ri = 2*r*self.rslot(i)
            self.left[-1 if i == 0 else self.h+i-1] = li
            for a in range(r):
                self.left[li+a] = li+a+1
                self.right[ri+a] = ri+a
            self.right[ri+r] = self.h+i
        self.win = self.h+k-1
        assert len(set(self.left.values())) == len(set(self.right.values())) == k*(r+1)
        self.a_code = 'a'+'b'*(2*self.q)
        assert self.action(self.a_code) == self.act['a']

    def rslot(self, i):
        return self.k+i if i < 2 else i

    def action(self, w):
        p, q = self.I
        for c in w:
            x, y = self.act[c]
            p = tuple(x[i] for i in p)
            q = tuple(y[i] for i in q)
        return p, q

    @lru_cache(None)
    def swap(self, sign, i):
        n = len(self.I[sign])
        rot = self.a_code if sign == 0 else 'b'
        trans = 'b'*self.q if sign == 0 else self.a_code*self.p
        # Even powers of the appropriate letter generate isolated rotations.
        s = ((-i) % n)
        if s % 2:
            s += n
        w = rot*s + trans + rot*((-s) % (2*n))
        expect = list(self.I)
        expect[sign] = extend(n, [(i, i+1), (i+1, i)])
        assert self.action(w) == tuple(expect)
        return w

    @lru_cache(None)
    def program(self, pair):
        out = []
        for sign, perm in enumerate(pair):
            a = list(perm)
            for end in reversed(range(len(a))):
                pos = a.index(end)
                while pos < end:
                    a[pos], a[pos+1] = a[pos+1], a[pos]
                    out.append(self.swap(sign, pos))
                    pos += 1
            assert tuple(a) == self.I[sign]
        w = ''.join(out)
        assert re.fullmatch(r'(?:b|ab)*', w)
        assert self.action(w) == pair
        return w

    def with_tag(self, pair, tag, before):
        correction = inv(self.action(tag))
        if before:
            return tag + self.program(cat(correction, pair))
        return self.program(cat(pair, correction)) + tag

    def cut(self, phi, source, dest):
        pos, neg = {}, {}
        for i in range(self.k):
            for slot, z in [(i, dest[phi[i]]), (self.rslot(i), source[phi[i]])]:
                x, y = self.fam[z]
                base = slot*(2*self.r)
                for table, values in [(pos, y), (neg, x)]:
                    for j, a in enumerate(values):
                        assert table.setdefault(base+j, base+a) == base+a
        # Complete each slot internally. Unused labels must stay in their slots.
        def finish(n, table):
            v = list(range(n))
            for s in range(self.k+2):
                b = 2*self.r*s
                p = extend(2*self.r, ((i-b, t-b) for i, t in table.items()
                                      if b <= i < b+2*self.r))
                v[b:b+2*self.r] = [b+j for j in p]
            return tuple(v)
        return finish(self.p, pos), finish(self.q, neg)

    def marker(self, phi, psi):
        pairs = []
        cont = []
        for i in range(self.k):
            j = psi.index(phi[i])
            for u in range(2*self.r):
                pairs.append((2*self.r*i+u, 2*self.r*self.rslot(j)+u))
            cont.append((self.h+i, self.h+j))
        return extend(self.p, pairs), extend(self.q, pairs+cont)

    def run(self, pair):
        pos, neg_inv = pair
        neg = inverse(neg_inv)
        z = -1
        seen = set()
        while z in self.left:
            assert z not in seen, 'reachable cycle'
            seen.add(z)
            y = pos[self.left[z]]
            if y not in self.right:
                return False
            z = neg[self.right[y]]
        return z == self.win

    def run_letters(self, w):
        """Literal passes on the original binary letters, without products."""
        if not grammar.fullmatch(w):
            return False
        neg = {c: inverse(v[1]) for c, v in self.act.items()}
        z = -1
        seen = set()
        while z in self.left:
            assert z not in seen
            seen.add(z)
            y = self.left[z]
            for c in w:
                y = self.act[c][0][y]
            if y not in self.right:
                return False
            z = self.right[y]
            for c in reversed(w):
                z = neg[c][z]
        return z == self.win

    def encode(self, layers):
        """An endpoint contributes one half, an internal cut both halves."""
        pieces = []
        for d, (phi, edges) in enumerate(layers):
            assert edges or 0 < d < len(layers)-1
            if d:
                marker = self.marker(layers[d-1][0], phi)
                pieces.append(self.with_tag(marker, MID, True))
            for u, v in edges:
                a = self.cut(phi, u, v)
                if d:
                    pieces.append(self.with_tag(inv(a), END, False))
                if d+1 < len(layers):
                    pieces.append(self.with_tag(a, START, True))
        return ''.join(pieces)

    def star(self, w):
        # Enumerate every possible raw split. No external description of
        # the encoded layers, edges, or permutations enters this procedure.
        cand = [0]+[m.start()+len(END) for m in re.finditer(END+START, w)]+[len(w)]
        reachable = {0}
        for i, start in enumerate(cand):
            if start not in reachable:
                continue
            for end in cand[i+1:]:
                if self.run_letters(w[start:end]):
                    reachable.add(end)
        return len(w) in reachable


def comparison_tests(k, r):
    p = Ports(k, r)
    perms = list(permutations(range(k)))
    words = codes(k, len(p.fam))
    tot = 0
    for phi, psi in product(perms, repeat=2):
        m = p.marker(phi, psi)
        for x, y in product(words, repeat=2):
            a, b = p.cut(phi, x, x), p.cut(psi, y, y)
            assert p.run(cat(cat(a, m), inv(b))) == (x == y)
            tot += 1
    print('port comparisons k=%d r=%d: %d codes, %d pairs' % (k, r, len(words), tot))


def star_tests():
    k, r = 3, 1
    p = Ports(k, r)
    words = codes(k, len(p.fam))
    perms = list(permutations(range(k)))
    rng = Random(103)
    counts = [0, 0]
    lengths = []
    for trial in range(24):
        src, dst = rng.choice(words), rng.choice(words)
        layers = [(rng.choice(perms), [(src, src)])]
        live = {src}
        for d in range(trial % 5):
            phi = rng.choice(perms)
            edges = [(x, y) for x in words for y in words
                     if all(x[j] == y[j] for j in phi[2:]) and rng.randrange(4)]
            layers.append((phi, edges))
            live = {y for x, y in edges if x in live}
        layers.append((rng.choice(perms), [(dst, dst)]))
        w = p.encode(layers)
        assert p.star(w) == (dst in live)
        counts[dst in live] += 1
        lengths.append(len(w))
    assert all(counts)
    print('binary star tests: %d no, %d yes, max length %d' % (*counts, max(lengths)))


if __name__ == '__main__':
    label_tests()
    comparison_tests(3, 1)
    comparison_tests(2, 2)
    star_tests()
