#!/usr/bin/env python3
"""Shared-channel binary construction. Run with Python 3 and assertions.

Checks triangular tests, direct reachability in the nondeterministic tape
graph, and star membership on fully programmed binary examples. No imports
from other verification scripts are required.
"""
import re
from collections import Counter, deque
from itertools import combinations, product, permutations
from math import comb
from random import Random


def family(r):
    out = []
    slots = range(3*r+1)
    for x in combinations(slots, r):
        for y in combinations([i for i in slots if i not in x], r+1):
            key = tuple(t for a, b in zip(y, x) for t in (a, -b)) + (y[-1],)
            out.append((key, x, y))
    assert len(out) == comb(3*r+1, r)*comb(2*r+1, r+1)
    return [(x, y) for key, x, y in sorted(out)]


def test_triangles():
    for r in (1, 2):
        fam = family(r)
        for i, (x, y) in enumerate(fam):
            left = dict(zip((-1,)+x, y))
            for j, (u, v) in enumerate(fam):
                right = dict(zip(v, u+(-2,)))
                s = -1
                for _ in range(r+1):
                    if s not in left or left[s] not in right:
                        break
                    s = right[left[s]]
                assert s not in left or left[s] not in right
                assert s != -2 or i >= j
                assert i != j or s == -2
        print('disjoint triangular labels r=%d: %d pairs' % (r, len(fam)**2))


def extend(n, part):
    d = dict(part)
    unused = iter(sorted(set(range(n))-set(d.values())))
    p = tuple(d[i] if i in d else next(unused) for i in range(n))
    assert sorted(p) == list(range(n))
    return p


def inverse(p):
    a = [0]*len(p)
    for i, j in enumerate(p):
        a[j] = i
    return tuple(a)


def then(p, q):
    return tuple(q[j] for j in p)


START, END, SEP = 'aab', 'aaab', 'aaaab'
group = '(?:b|ab|aaabaab)*'
grammar = re.compile(START + group + SEP + group + END)


class Machine:
    def __init__(self, k, r):
        self.k, self.r = k, r
        self.fam = family(r)
        self.width = 3*r+1
        self.h = self.width*(k+2)
        n = self.n = self.h+k
        self.I = tuple(range(n))
        # C is a cycle, then S swaps 0 and 1. Thus b fixes 0.
        self.C = self.I[1:] + (0,)
        self.bits = {'a': self.C, 'b': then(self.C, (1, 0)+self.I[2:])}
        self.rev = {c: inverse(p) for c, p in self.bits.items()}
        self.left, self.right = {}, {}
        for i in range(k):
            l, m = self.width*i, self.width*self.bank(i)
            # In each base bank the first r cells are X, the next r+1 are Y.
            self.left[-1 if i == 0 else self.h+i-1] = l+r
            for a in range(r):
                self.left[l+a] = l+r+1+a
                self.right[m+r+a] = m+a
            self.right[m+2*r] = self.h+i
        self.win = self.h+k-1
        assert set(self.left).isdisjoint(self.left.values())
        assert set(self.right).isdisjoint(self.right.values())
        assert self.win not in self.left.values()

    def bank(self, i):
        return self.k+i if i < 2 else i

    def action(self, w):
        a = self.I
        for c in w:
            a = then(a, self.bits[c])
        return a

    def program(self, perm):
        # ab^{-1} swaps 0 and n-1. Conjugate by powers of b.
        n = self.n
        def swap(i):
            assert 0 < i < n
            return 'b'*((n-1-i) % (n-1)) + 'a' + 'b'*(n-2+i)
        parts = []
        p = list(perm)
        for i in range(1, n):
            if p[i] != i:
                j = p.index(i)
                if j:
                    parts.extend((swap(i), swap(j), swap(i)))
                else:
                    parts.append(swap(i))
                p[i], p[j] = p[j], p[i]
        w = ''.join(parts)
        assert re.fullmatch('(?:ab|b)*', w)
        assert self.action(w) == perm
        return w

    def tag(self, g, s):
        h = inverse(self.action(s))
        if s == END:
            return self.program(then(g, h)) + s
        return s + self.program(then(h, g))

    def cuts(self, phi, x, y):
        pairs = {}
        for i in range(self.k):
            for bank, rank in ((i, y[phi[i]]), (self.bank(i), x[phi[i]])):
                off = self.width*bank
                u, v = self.fam[rank]
                for j, t in enumerate(u+v):
                    assert pairs.setdefault(off+j, off+t) == off+t
        # Complete inside each bank. Continuations are fixed.
        a = []
        for j in range(self.k+2):
            b = j*self.width
            mapping = [(i-b, t-b) for i, t in pairs.items() if b <= i < b+self.width]
            a.extend(b+c for c in extend(self.width, mapping))
        return tuple(a)+self.I[self.h:]

    def marker(self, phi, psi):
        d = {}
        for i in range(self.k):
            j = psi.index(phi[i])
            for t in range(self.width):
                d[self.width*i+t] = self.width*self.bank(j)+t
            d[self.h+i] = self.h+j
        return extend(self.n, d)

    def endpoints(self, p):
        """Evaluate the compressed graph of endmarker turns."""
        q = inverse(p)
        s = -1
        used = set()
        while s in self.left:
            assert s not in used
            used.add(s)
            t = p[self.left[s]]
            if t not in self.right:
                return False
            s = q[self.right[t]]
        return s == self.win

    def literal(self, w):
        """Explore configurations directly, retaining reversals and stays.

        The left virtual edge acts by C. A raw left-marker state u is
        interpreted as C(u). Negative moves enter two special helper states
        only for channels 0 and 1, whose inverses need the previous symbol.
        """
        n, m = self.n, len(w)
        todo = deque([(1, self.left[-1])])
        visited = set()
        def backwards(i, z):
            return i-1, (n+z if z < 2 else z-1)
        while todo:
            i, s = todo.popleft()
            if (i, s) in visited:
                continue
            visited.add((i, s))
            if s >= n:
                assert 0 <= i <= m
                todo.append((i, self.rev[w[i-1] if i else 'a'][s-n]))
            elif i == 0:
                t = self.C[s]
                if t == self.win:
                    return True
                if t in self.left:
                    todo.append((1, self.left[t]))
            elif i == m+1:
                if s in self.right:
                    todo.append(backwards(i, self.right[s]))
            else:
                todo.append((i+1, self.bits[w[i-1]][s]))
                todo.append(backwards(i, s))
        return False

    def encode(self, layers):
        chunks = []
        for d, (phi, edges) in enumerate(layers):
            if d:
                chunks.append(self.tag(self.marker(layers[d-1][0], phi), SEP))
            for x, y in edges:
                a = self.cuts(phi, x, y)
                if d:
                    chunks.append(self.tag(inverse(a), END))
                if d+1 < len(layers):
                    chunks.append(self.tag(a, START))
        return ''.join(chunks)

    def star(self, w):
        positions = [0]+[m.start()+len(END) for m in re.finditer(END+START, w)]+[len(w)]
        accessible = {0}
        for i, start in enumerate(positions):
            if start in accessible:
                for end in positions[i+1:]:
                    factor = w[start:end]
                    if grammar.fullmatch(factor):
                        result = self.literal(factor)
                        assert result == self.endpoints(self.action(factor))
                        if result:
                            accessible.add(end)
        return len(w) in accessible


def checks():
    test_triangles()
    p = Machine(3, 1)
    for i in range(11):
        for letters in product('ab', repeat=i):
            w = ''.join(letters)
            assert p.literal(w) == p.endpoints(p.action(w))
    print('direct configuration tests, lengths 0..10: 2047')
    all_codes = list(product(range(len(p.fam)), repeat=p.k))
    rank = Counter(map(sum, all_codes)).most_common(1)[0][0]
    codes = [z for z in all_codes if sum(z) == rank]
    perms = list(permutations(range(p.k)))
    # Choose equal and unequal code pairs explicitly.
    rng = Random(841)
    for trial in range(500):
        x = rng.choice(codes)
        y = x if trial % 3 == 0 else rng.choice(codes)
        phi, psi = rng.choice(perms), rng.choice(perms)
        g = then(p.cuts(phi, x, x), p.marker(phi, psi))
        g = then(g, inverse(p.cuts(psi, y, y)))
        assert p.endpoints(g) == (x == y)
    print('fixed-sum layer: %d codes, 500 comparisons' % len(codes))
    results = [0, 0]
    longest = 0
    for trial in range(12):
        src = rng.choice(codes)
        layers = [(rng.choice(perms), [(src, src)])]
        live = {src}
        for d in range(1+trial % 2):
            phi = rng.choice(perms)
            edges = []
            for x in [rng.choice(sorted(live)), rng.choice(codes)]:
                choices = [c for c in codes if c[phi[2]] == x[phi[2]]]
                edges.append((x, rng.choice(choices)))
            layers.append((phi, edges))
            live = {y for x, y in edges if x in live}
        dst = rng.choice(sorted(live) if trial % 2 else sorted(set(codes)-live))
        layers.append((rng.choice(perms), [(dst, dst)]))
        w = p.encode(layers)
        result = p.star(w)
        assert result == (dst in live)
        results[result] += 1
        longest = max(longest, len(w))
    print('shared-channel star: %d no, %d yes, max length %d' % (*results, longest))


if __name__ == '__main__':
    checks()
