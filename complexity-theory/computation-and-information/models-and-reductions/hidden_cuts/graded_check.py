"""Finite checks of the graded interval argument. Python 3, assertions on.

Each bit of the output is labeled by its original start position. Every
assignment of input flags is therefore covered by a successful comparison
for one fixed word, initial tuple, and forbidden tuple. The loop over
parameters computes observers in parallel for testing only.
"""
from itertools import product
from random import Random


def compose(f, g):
    return tuple(g[i] for i in f)


def update(start, letter):
    m, n, v = letter
    return (m[start[0]] | v,) + tuple(m[y] | n[x] for x, y in zip(start, start[1:]))


def safe(state, forbid):
    return not any(x & y for x, y in zip(state, forbid))


def predecessor(t, mask):
    return sum(i for i in (1 << j for j in range((len(t)-1).bit_length())) if t[i] & mask)


def back(forbid, fail, letter):
    m, n, v = letter
    return (tuple(predecessor(m, x) | predecessor(n, y)
                  for x, y in zip(forbid, forbid[1:]+(0,))), fail or bool(v & forbid[0]))


class Trial:
    def __init__(self, w):
        self.width = w
        self.full = (1 << w)-1
        self.sets = range(1 << w)
        self.eye = tuple(self.sets)
        self.maps = []
        for rows in product(self.sets, repeat=w):
            arr = []
            for x in self.sets:
                mask = 0
                for k, value in enumerate(rows):
                    if (x >> k) & 1:
                        mask |= value
                arr.append(mask)
            self.maps.append(tuple(arr))
        affine = {tuple(v | a for a in m) for m in self.maps for v in self.sets}
        self.rank = {a: len({compose(f, a) for f in affine}) for a in affine}
        self.ranks = sorted(set(self.rank.values()))
        self.active_cases = 0

    def observe(self, word, start, forbid, flags):
        length = len(word)
        out = [0]*(length+1)
        if not start:
            mask = 0
            for j in range(length+1):
                mask |= flags[j]
                out[j] = mask
            return out
        if safe(start, forbid):
            out = list(flags)  # empty intervals
        affine = [tuple(z | v for z in m) for m, _, v in word]
        for r in self.ranks:
            cuts, D = [0], [None]
            d = self.eye
            for i, a in enumerate(affine):
                d = compose(d, a)
                if self.rank[d] <= r:
                    cuts.append(i+1)
                    D.append(d)
                    d = self.eye
            stretches = []
            c = None
            for a in range(1, len(cuts)):
                if self.rank[D[a]] < r:
                    c = None
                    continue
                if c is None or self.rank[compose(c, D[a])] < r:
                    stretches.append([])
                    c = D[a]
                else:
                    c = compose(c, D[a])
                stretches[-1].append((a, c))
            # stop[u] is the first cut not in the block of outputs from p_u.
            stop = cuts[1:]+[length+1]
            for barrier in product(self.sets, repeat=len(start)):
                first = [0]*len(cuts)
                second = [0]*len(cuts)
                for a, z in enumerate(cuts[1:], 1):
                    bad = tuple(self.full ^ x for x in barrier)
                    fail = False
                    # The two possible backward accumulators for each cut
                    # are evaluated from the adjacent boundaries separately.
                    for i in reversed(range(cuts[max(0, a-2)], z)):
                        bad, fail = back(bad, fail, word[i])
                        if not fail and safe(start, bad):
                            act = first if i >= cuts[a-1] else second
                            act[a] |= flags[i]
                    if first[a]:
                        state = barrier
                        for j in range(z, stop[a]):
                            if safe(state, forbid):
                                out[j] |= first[a]
                            if j+1 < stop[a]:
                                state = update(state, word[j])
                for stretch in stretches:
                    left = cuts[stretch[0][0]]
                    end = stop[stretch[-1][0]]
                    for seed in self.sets:
                        active = [0]*(end-left)
                        for a, c in stretch:
                            if c[seed] == barrier[0]:
                                active[cuts[a]-left] = second[a]
                        if not any(active):
                            continue
                        self.active_cases += 1
                        # The common lowest layer is propagated all the way
                        # through the current stretch, even before activation.
                        t = stretch[0][1][seed]
                        layers = [t]
                        smaller = []
                        for j in range(left, end-1):
                            m, n, _ = word[j]
                            smaller.append((m, n, n[t]))
                            t = affine[j][t]
                            layers.append(t)
                        assert all(layers[cuts[a]-left] == c[seed] for a, c in stretch)
                        result = self.observe(smaller, barrier[1:], forbid[1:], active)
                        for j in range(end-left):
                            if not (layers[j] & forbid[0]):
                                out[left+j] |= result[j]
        return out

    def check(self, word, start, forbid):
        n = len(word)
        flags = [1 << i for i in range(n+1)]
        truth = [0]*(n+1)
        for i in range(n+1):
            s = start
            for j in range(i, n+1):
                if safe(s, forbid):
                    truth[j] |= flags[i]
                if j < n:
                    s = update(s, word[j])
        assert self.observe(word, start, forbid, flags) == truth


def main():
    rng = Random(821)
    for width, reps in [(1, 80), (2, 120)]:
        trial = Trial(width)
        count = 0
        for test in range(reps):
            d = 1 + test % 3
            n = rng.randint(0, 8)
            start = tuple(rng.choices(trial.sets, k=d))
            forbid = tuple(rng.choices(trial.sets, k=d))
            word = [(rng.choice(trial.maps), rng.choice(trial.maps), rng.choice(trial.sets))
                    for _ in range(n)]
            trial.check(word, start, forbid)
            count += (n+1)*(n+2)//2
        print('width', width, 'words', reps, 'intervals', count, 'recursive calls', trial.active_cases)
    print('Graded checks passed.')


if __name__ == '__main__':
    main()
