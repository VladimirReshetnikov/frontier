"""Exact independent sampling via arbitrary witnesses or yes/no queries.

An executable model using random dense binary matrices and a tiny explicit
oracle. Uses only integer random choices. For mathematics use fresh fair bits.
The optional enumerative factory exit keeps the algorithm in polynomial space.
"""
from dataclasses import dataclass
from random import SystemRandom

@dataclass(frozen=True)
class Cell:
    rows: tuple = ()
    target: int = 0      # row i gives bit i (first row in low bit)
    skip: int | None = None
    fixed: int = 0       # additional unit restrictions
    bits: int = 0

    def contains(self, x):
        return (x != self.skip and (x & self.fixed) == self.bits and
                all(((a & x).bit_count() & 1) == (self.target >> i & 1)
                    for i, a in enumerate(self.rows)))

def apply(rows, x):
    return sum(((a & x).bit_count() & 1) << i for i, a in enumerate(rows))

class FiniteOracle:
    """Sets are internal to this test oracle. The sampling code sees only ask."""
    def __init__(self, values, *, largest=False, decision=False):
        self._values = sorted(set(values), reverse=largest)
        self.calls = 0
        self.decision = decision

    def ask(self, cell):
        self.calls += 1
        x = next((x for x in self._values if cell.contains(x)), None)
        return x is not None if self.decision else x

def free_positions(rows, n):
    """Nonpivot coordinates determine a point within each nonempty cell."""
    pivots = {}
    for v in rows:
        while v:
            i = v.bit_length()-1
            if i not in pivots:
                pivots[i] = v
                break
            v ^= pivots[i]
    return pivots, [i for i in range(n) if i not in pivots]

def odds(coin, rng, cutoff=None, residual=None):
    """Return a bit of mean q/(1-q) for q<=1/5. No real arithmetic."""
    i, h = 0, 1
    while True:
        if i == cutoff:
            return residual(i, h)
        u = 1 << i
        top = 32*u
        while 0 < h < top:
            if coin():
                h -= 1
            elif rng.randrange(2*u-1) < u:      # 1/c_i
                h += 1
        if h == 0:
            return True
        for _ in range(top):                   # c_i / c_(i+1)
            if rng.randrange(4*u-1) == 0:
                return False
        i += 1

class Sampler:
    def __init__(self, n, ask, *, decision=False, rng=None, bounded_space=True):
        if n < 1:
            raise ValueError("positive width required")
        self.n, self.d = n, n+2
        self.ask, self.decision = ask, decision
        self.rng = SystemRandom() if rng is None else rng
        self.cutoff = 10*(self.n*self.d+self.d+10) if bounded_space else None

    def hit(self, cell):
        a = self.ask(cell)
        return a if self.decision else a is not None

    def witness(self, rows, target):
        if not self.decision:
            return self.ask(Cell(rows, target))
        if not self.hit(Cell(rows, target)):
            return None
        pivots, free = free_positions(rows, self.n)
        x, mask = 0, 0
        for i in free:
            mask |= 1 << i
            if not self.hit(Cell(rows, target, fixed=mask, bits=x)):
                x |= 1 << i
        # Solve the equations by elimination including the right hand sides.
        eq = {}
        for i, v in enumerate(rows):
            b = (target >> i) & 1
            while v:
                j = v.bit_length()-1
                if j not in eq:
                    eq[j] = v, b
                    break
                z, c = eq[j]
                v, b = v ^ z, b ^ c
            else:
                assert b == 0
        assert set(eq) == set(pivots)
        for j in sorted(eq):
            v, b = eq[j]
            x |= (b ^ ((v & x).bit_count() & 1)) << j
        return x

    def rows(self, m):
        return tuple(self.rng.getrandbits(self.n) for _ in range(m))

    def empty_coin(self, m):
        return not self.hit(Cell(self.rows(m), self.rng.getrandbits(m)))

    def scale(self, floor=0):
        rows, b = self.rows(self.d), self.rng.getrandbits(self.d)
        lo, hi = 0, self.d       # hi doubles as sentinel
        while hi-lo > 1:
            j = (lo+hi)//2
            if self.hit(Cell(rows[:j], b % (1 << j))):
                lo = j
            else:
                hi = j
        return max(floor, min(self.d, hi+1))

    def proposal(self, m):
        rows, b = self.rows(self.d), self.rng.getrandbits(self.d)
        for j in range(m, self.d+1):
            a, z = rows[:j], b % (1 << j)
            x = self.witness(a, z)
            if x is None or not self.hit(Cell(a, z, x)):
                return x
        return None

    def p_coin(self, m, x):
        j = m
        while j < self.d and self.rng.getrandbits(1):
            j += 1
        a = self.rows(j)
        return not self.hit(Cell(a, apply(a, x), x))

    def residual(self, m, x, i, h):
        """Finite fallback. Exponential time on a vanishingly rare branch."""
        # Counts E and P have denominators 2^(nd+m) and 2^(nd+d-m).
        E = P = 0
        mask = (1 << self.n)-1
        for z in range(1 << (self.n*self.d)):
            a = tuple((z >> (j*self.n)) & mask for j in range(self.d))
            E += sum(not self.hit(Cell(a[:m], b)) for b in range(1 << m))
            for j in range(m, self.d+1):
                if not self.hit(Cell(a[:j], apply(a[:j], x), x)):
                    P += 1 << (self.d-j)
                    break
        num = ((2 << i)-1)*E*(1 << (self.d-m))
        den = (1 << i)*32*P*(1 << m)
        assert 0 <= 2*num <= den and den > 0
        for _ in range(h):
            if self.rng.randrange(den) >= num:
                return False
        return True

    def trial(self, m):
        if not self.empty_coin(m):
            return None
        x = self.proposal(m)
        if x is None:
            return None
        def race():
            while True:
                if self.rng.getrandbits(1):
                    if self.rng.getrandbits(5) == 0 and self.empty_coin(m):
                        return True
                elif self.p_coin(m, x):
                    return False
        def complete(i, h):
            return self.residual(m, x, i, h)
        return x if odds(race, self.rng, self.cutoff, complete) else None

    def small_set(self, limit):
        """Stop the prefix traversal once limit distinct leaves have appeared."""
        stack, found = [(0, 0)], []
        while stack:
            k, x = stack.pop()
            if not self.hit(Cell(fixed=(1 << k)-1, bits=x)):
                continue
            if k == self.n:
                found.append(x)
                if len(found) == limit:
                    return None
            else:
                stack.extend([(k+1, x | (1 << k)), (k+1, x)])
        return found

    def sample(self, t=1):
        """Return t independent draws with replacement, or None for empty."""
        if t < 1:
            raise ValueError("positive batch length required")
        floor = 0
        if self.decision:
            short = self.small_set(t)
            if short is not None:
                return [self.rng.choice(short) for _ in range(t)] if short else None
            floor = t.bit_length()-1
        elif not self.hit(Cell()):
            return None
        if t > (1 << self.n):   # enumerate once for huge batches
            all_points = self.small_set(t)
            return [self.rng.choice(all_points) for _ in range(t)]
        while True:
            m = self.scale(floor)
            out = []
            for _ in range(16384*t):
                x = self.trial(m)
                if x is not None:
                    out.append(x)
                    if len(out) == t:
                        return out

