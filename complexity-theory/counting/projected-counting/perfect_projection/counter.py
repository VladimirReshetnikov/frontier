"""Unbiased projected cardinality estimates using only yes/no queries."""
from fractions import Fraction
from sampler import Sampler, Cell

def inverse_gate(h, occupied):
    """Largest 2^v satisfying occupied * 2^(2v) <= 2^h."""
    assert 1 <= occupied <= (1 << h)
    return 1 << ((h-(occupied-1).bit_length())//2)

class CounterByDecisions(Sampler):
    def __init__(self,n,ask,*,rng=None):
        super().__init__(n,ask,decision=True,rng=rng)

    def count_level(self, base, suffix):
        m = len(base.rows)
        rows = base.rows+tuple(suffix)
        count = 0
        stack = [(m, base.target)]
        while stack:
            j,b = stack.pop()
            if not self.hit(Cell(rows[:j], b)):
                continue
            if j == len(rows):
                count += 1
            else:
                stack.extend(((j+1,b),(j+1,b+(1<<j))))
        return count

    def refine(self, base, rows=None, ticket=None):
        """Return unbiased estimate of cardinality within base. Optional
        parameters rows and ticket expose the experiment to exact tests."""
        if not self.hit(base):
            return 0
        a = self.rows(2*self.n) if rows is None else rows
        a = a + tuple(1 << i for i in range(self.n))
        denominator = 1 << (3*self.n)
        if ticket is None:
            ticket = self.rng.getrandbits(3*self.n)
        z = y = 1
        for h in range(3*self.n):
            weight = inverse_gate(h,y)
            if ticket*weight >= denominator:
                break
            y1 = self.count_level(base,a[:h+1])
            z += (y1-y)*weight
            y = y1
        return z

    def first_empty(self):
        a,b = self.rows(self.d),self.rng.getrandbits(self.d)
        lo, hi = 0, self.d
        while hi-lo > 1:
            j = (lo+hi)//2
            if self.hit(Cell(a[:j],b % (1 << j))):
                lo = j
            else:
                hi = j
        return hi

    def estimate(self, r=1):
        if r < 1:
            raise ValueError("positive repetitions required")
        if not self.hit(Cell()):
            return Fraction(0)
        m = sorted(self.first_empty() for _ in range(5))[2]
        total = sum(self.refine(Cell(self.rows(m),self.rng.getrandbits(m)))
                    for _ in range(r))
        return Fraction(total*(1 << m),r)

