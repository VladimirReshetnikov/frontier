"""Boolean relation and CNF reference models for moment projection counting.

All counting here is exhaustive. These routines validate the reductions and
probability laws on small instances; they are not the claimed fast solvers.
Visible bit 0 is the least significant bit. Rank order is numerical order.
"""

from dataclasses import dataclass
from random import SystemRandom

from moments import positive_indicator, restricted_count


def fixed_matches(value, fixed):
    return all(((value >> bit) & 1) == state for bit, state in fixed.items())


def validate_fixed(bits, fixed):
    fixed = dict(fixed or {})
    if any(not isinstance(bit, int) or not 0 <= bit < bits or state not in (0, 1)
           for bit, state in fixed.items()):
        raise ValueError("invalid visible restriction")
    return fixed


@dataclass(frozen=True)
class CNF:
    visible_bits: int
    hidden_bits: int
    clauses: tuple

    def __post_init__(self):
        if self.visible_bits < 0 or self.hidden_bits < 0:
            raise ValueError("negative variable count")
        object.__setattr__(self, "clauses", tuple(tuple(c) for c in self.clauses))
        if any(not isinstance(lit, int) or lit == 0 or abs(lit) > self.variables
               for clause in self.clauses for lit in clause):
            raise ValueError("literal outside the declared variable range")

    @property
    def variables(self):
        return self.visible_bits + self.hidden_bits

    def accepts(self, assignment):
        if not 0 <= assignment < (1 << self.variables):
            raise ValueError("assignment outside the declared range")
        return all(any(bool((assignment >> (abs(lit) - 1)) & 1) == (lit > 0)
                       for lit in clause) for clause in self.clauses)

    def count_bruteforce(self):
        return sum(self.accepts(a) for a in range(1 << self.variables))

    def fibres(self):
        # Enumerating the full declared range preserves unused/free variables.
        return tuple(sum(self.accepts(x | (y << self.visible_bits))
                         for y in range(1 << self.hidden_bits))
                     for x in range(1 << self.visible_bits))

    def replicate(self, copies, fixed=None):
        """Compile conjunction_i F(x,y_i), preserving the original width.

        The hidden assignments are ordered and may repeat. Restrictions are
        added once to the shared visible variables, not once per replica.
        """
        if not isinstance(copies, int) or copies < 1:
            raise ValueError("positive integer copy count required")
        fixed = validate_fixed(self.visible_bits, fixed)
        clauses = []
        for copy in range(copies):
            for clause in self.clauses:
                mapped = []
                for lit in clause:
                    variable = abs(lit)
                    if variable > self.visible_bits:
                        variable += copy * self.hidden_bits
                    mapped.append(variable if lit > 0 else -variable)
                clauses.append(tuple(mapped))
        clauses.extend(((bit + 1) if state else -(bit + 1),)
                       for bit, state in sorted(fixed.items()))
        return CNF(self.visible_bits, copies * self.hidden_bits, tuple(clauses))


class ProjectionIndex:
    """Small exact model of global preprocessing, restricted counts, and ranks."""

    def __init__(self, fibres, max_distinct=None):
        self.fibres = tuple(fibres)
        length = len(self.fibres)
        if not length or length & (length - 1):
            raise ValueError("the fibre table must have power-of-two length")
        if any(not isinstance(a, int) or a < 0 for a in self.fibres):
            raise ValueError("nonnegative integer fibre sizes required")
        self.visible_bits = length.bit_length() - 1
        self.result = positive_indicator(self.moment, max_distinct)
        if self.result.count.denominator != 1:
            raise AssertionError("integer fibres must give an integer support size")
        self.size = int(self.result.count)

    def moment(self, t, fixed=None):
        if t < 1:
            raise ValueError("only positive moments are available")
        fixed = validate_fixed(self.visible_bits, fixed)
        return sum(a ** t for x, a in enumerate(self.fibres)
                   if fixed_matches(x, fixed))

    def count(self, fixed=None):
        fixed = validate_fixed(self.visible_bits, fixed)
        answer = restricted_count(self.result.coefficients,
                                  lambda t: self.moment(t, fixed))
        if answer.denominator != 1 or answer < 0:
            raise AssertionError("restricted support size is a nonnegative integer")
        return int(answer)

    def rank(self, x):
        if not isinstance(x, int) or not 0 <= x < len(self.fibres) or not self.fibres[x]:
            raise ValueError("rank requires a point in the projected support")
        fixed, rank = {}, 0
        for bit in reversed(range(self.visible_bits)):
            state = (x >> bit) & 1
            if state:
                rank += self.count({**fixed, bit: 0})
            fixed[bit] = state
        return rank

    def unrank(self, rank):
        if not isinstance(rank, int) or not 0 <= rank < self.size:
            raise ValueError("rank outside the projected support")
        fixed, x = {}, 0
        for bit in reversed(range(self.visible_bits)):
            zero_count = self.count({**fixed, bit: 0})
            if rank < zero_count:
                fixed[bit] = 0
            else:
                fixed[bit] = 1
                x |= 1 << bit
                rank -= zero_count
        if rank or not self.fibres[x]:
            raise AssertionError("unranking invariant failed")
        return x

    def sample(self, rng=None):
        """Exact uniform sample with ideal independent random bits.

        Python's randrange uses rejection, so its number of random draws has
        no fixed worst-case bound. Empty support is reported by returning None.
        """
        if not self.size:
            return None
        rng = SystemRandom() if rng is None else rng
        return self.unrank(rng.randrange(self.size))
