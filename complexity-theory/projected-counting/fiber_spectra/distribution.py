"""Exact joint distributions, class access, and maximal coupling.

This module implements the reductions in the paper, using an exact ordinary
CNF counter as its only hard computational primitive.  The default counter in
cnf.py is exhaustive DPLL for small reference examples; this file does not
implement the imported asymptotically fast #SAT algorithm.  None of the access
or coupling algorithms enumerates the visible domain or hidden witnesses.

Visible coordinates of the two inputs are paired in their supplied order.
Random draws use exact integer tickets and SystemRandom by default.
"""

from __future__ import annotations

from fractions import Fraction
from random import SystemRandom

from cnf import compile_mixed, count_models
from moments import interpolation_coefficients, joint_histogram, total_variation as _tv
from projected import ProjectedCounter


class JointCounter:
    """Learn the joint fiber histogram of two relations on one visible domain.

    Each of ``left`` and ``right`` can be a ProjectedCounter or a CNF formula.
    A formula requires the corresponding ``left_visible``/``right_visible``
    argument.  Existing ProjectedCounter objects retain their marginal caches
    and counters.  ``counter`` supplies the exact counter for mixed queries;
    by default an existing marginal's counter is reused, or count_models when
    both inputs are formulas.

    ``oracle_calls`` counts new strictly mixed queries issued by this object.
    Marginal axis calls are delegated to the marginal counters, whose own call
    counts remain available.  ``histogram[(a,b)]`` counts visible words with
    left fiber a and right fiber b, including zero fibers and zero table cells.
    """

    def __init__(
        self, left, right, *, left_visible=None, right_visible=None, counter=None
    ):
        if counter is None:
            if isinstance(left, ProjectedCounter):
                counter = left.counter
            elif isinstance(right, ProjectedCounter):
                counter = right.counter
            else:
                counter = count_models
        self.counter = counter
        self.left = self._marginal(left, left_visible, counter)
        self.right = self._marginal(right, right_visible, counter)
        if len(self.left.visible) != len(self.right.visible):
            raise ValueError("The two relations need the same number of visible coordinates")
        self.nvisible = len(self.left.visible)
        self.domain_size = 1 << self.nvisible
        self.cache = {}
        self.oracle_calls = 0
        self.histogram = joint_histogram(
            self.left.spectrum,
            self.right.spectrum,
            self.moment,
            domain_size=self.domain_size,
            left_upper_bound=1 << (self.left.formula.nvars - self.nvisible),
            right_upper_bound=1 << (self.right.formula.nvars - self.nvisible),
        )
        self.left_nodes = tuple(sorted({a for a, b in self.histogram}))
        self.right_nodes = tuple(sorted({b for a, b in self.histogram}))
        self.left_total = self.left.spectrum.moment(1)
        self.right_total = self.right.spectrum.moment(1)
        self._left_indicators = {
            a: interpolation_coefficients(self.left_nodes, [int(c == a) for c in self.left_nodes])
            for a in self.left_nodes
        }
        self._right_indicators = {
            b: interpolation_coefficients(self.right_nodes, [int(c == b) for c in self.right_nodes])
            for b in self.right_nodes
        }
        self._polynomial_cache = {}
        self._count_cache = {}
        self._coupling_data = None

    @staticmethod
    def _marginal(item, visible, counter):
        if isinstance(item, ProjectedCounter):
            if visible is not None and tuple(visible) != item.visible:
                raise ValueError("An explicit visible list disagrees with its ProjectedCounter")
            return item
        if visible is None:
            raise ValueError("A CNF input requires its visible-variable list")
        return ProjectedCounter(item, visible, counter=counter)

    def _prefix(self, prefix):
        prefix = tuple(prefix)
        if len(prefix) > self.nvisible or any(bit not in (0, 1) for bit in prefix):
            raise ValueError("Invalid common visible prefix")
        return tuple(int(bit) for bit in prefix)

    def moment(self, i, j, prefix=()):
        """Return an exact mixed moment under a visible prefix.

        The (0,0) moment counts ambient visible words, including points outside
        both images.  An exponent-zero relation is omitted entirely, so its
        visible-only clauses cannot accidentally constrain an axis moment.
        """
        if not isinstance(i, int) or not isinstance(j, int) or min(i, j) < 0:
            raise ValueError("Moment orders must be nonnegative integers")
        prefix = self._prefix(prefix)
        if i == 0 and j == 0:
            return 1 << (self.nvisible - len(prefix))
        if j == 0:
            return self.left.moment(i, prefix)
        if i == 0:
            return self.right.moment(j, prefix)
        key = (i, j, prefix)
        if key not in self.cache:
            formula = compile_mixed(
                self.left.formula, self.left.visible, i,
                self.right.formula, self.right.visible, j,
                prefix,
            )
            value = self.counter(formula)
            if not isinstance(value, int) or value < 0:
                raise ValueError("The counter must return a nonnegative integer")
            self.cache[key] = value
            self.oracle_calls += 1
        return self.cache[key]

    def _classes(self, pairs):
        pairs = tuple(sorted(set(tuple(pair) for pair in pairs)))
        if any(pair not in self.histogram for pair in pairs):
            raise ValueError("A selected pair is not in the learned node grid")
        # Globally empty classes remain empty under every visible restriction.
        return tuple(pair for pair in pairs if self.histogram[pair])

    def _polynomial(self, pairs):
        """Cache the sum of outer products of the two Lagrange coefficient lists."""
        if pairs not in self._polynomial_cache:
            coefficients = {}
            for a, b in pairs:
                for i, left in enumerate(self._left_indicators[a]):
                    if not left:
                        continue
                    for j, right in enumerate(self._right_indicators[b]):
                        if right:
                            coefficients[i, j] = coefficients.get((i, j), Fraction(0)) + left * right
            self._polynomial_cache[pairs] = tuple(
                (i, j, coefficient)
                for (i, j), coefficient in sorted(coefficients.items()) if coefficient
            )
        return self._polynomial_cache[pairs]

    def count_classes(self, pairs, prefix=()):
        """Count a specified union of fiber-pair classes under a visible prefix."""
        pairs = self._classes(pairs)
        prefix = self._prefix(prefix)
        if not pairs:
            return 0
        if not prefix:
            return sum(self.histogram[pair] for pair in pairs)
        key = (pairs, prefix)
        if key not in self._count_cache:
            value = sum(
                (coefficient * self.moment(i, j, prefix)
                 for i, j, coefficient in self._polynomial(pairs)),
                Fraction(0),
            )
            if value.denominator != 1 or not 0 <= value <= (1 << (self.nvisible - len(prefix))):
                raise ValueError("The interpolated class count is invalid")
            self._count_cache[key] = value.numerator
        return self._count_cache[key]

    def class_count(self, a, b, prefix=()):
        """Count words in the exact multiplicity class (a,b) extending prefix."""
        return self.count_classes(((a, b),), prefix)

    def unrank_classes(self, pairs, rank):
        """Return the zero-based lexicographic rank-th word in a union of classes."""
        pairs = self._classes(pairs)
        count = self.count_classes(pairs)
        if not isinstance(rank, int) or not 0 <= rank < count:
            raise ValueError("The rank is outside the selected classes")
        prefix = ()
        for _ in range(self.nvisible):
            left = self.count_classes(pairs, prefix + (0,))
            if rank < left:
                prefix += (0,)
            else:
                rank -= left
                prefix += (1,)
        return prefix

    def unrank_class(self, a, b, rank):
        """Return the rank-th word in one exact fiber-pair class."""
        return self.unrank_classes(((a, b),), rank)

    def rank_classes(self, pairs, assignment):
        """Rank a word in the selected classes, rejecting nonmembers."""
        pairs = self._classes(pairs)
        assignment = self._prefix(assignment)
        if len(assignment) != self.nvisible or self.count_classes(pairs, assignment) != 1:
            raise ValueError("The word is not a member of the selected classes")
        prefix, result = (), 0
        for bit in assignment:
            if bit:
                result += self.count_classes(pairs, prefix + (0,))
            prefix += (bit,)
        return result

    def rank_class(self, a, b, assignment):
        """Rank a word in one exact fiber-pair class."""
        return self.rank_classes(((a, b),), assignment)

    def sample_classes(self, pairs, rng=None):
        """Sample a word exactly uniformly from a specified union of classes."""
        pairs = self._classes(pairs)
        count = self.count_classes(pairs)
        if not count:
            raise ValueError("The selected classes contain no visible words")
        rng = rng or SystemRandom()
        return self.unrank_classes(pairs, rng.randrange(count))

    def sample_class(self, a, b, rng=None):
        """Sample exactly uniformly from a single nonempty multiplicity class."""
        return self.sample_classes(((a, b),), rng)

    def total_variation(self):
        """Return the exact rational total variation of the normalized laws."""
        return _tv(self.histogram, self.left_total, self.right_total)

    def distinguishing_classes(self):
        """Return the classes where the left law has strictly larger probability."""
        if min(self.left_total, self.right_total) < 1:
            raise ValueError("Both relation masses must be positive")
        return tuple(
            (a, b) for a, b in sorted(self.histogram)
            if self.histogram[a, b] and a * self.right_total > b * self.left_total
        )

    def _prepare_coupling(self):
        if self._coupling_data is not None:
            return self._coupling_data
        z_left, z_right = self.left_total, self.right_total
        if min(z_left, z_right) < 1:
            raise ValueError("Maximal coupling requires two positive total masses")
        common, residual_left, residual_right = [], [], []
        for pair, count in sorted(self.histogram.items()):
            if count == 0:
                continue
            a, b = pair
            weights = (
                min(a * z_right, b * z_left),
                max(a * z_right - b * z_left, 0),
                max(b * z_left - a * z_right, 0),
            )
            for target, per_word in zip((common, residual_left, residual_right), weights):
                if per_word:
                    target.append((pair, per_word, count * per_word))
        denominator = z_left * z_right
        overlap = sum(mass for pair, per_word, mass in common)
        residual = denominator - overlap
        if (sum(mass for pair, per_word, mass in residual_left) != residual
                or sum(mass for pair, per_word, mass in residual_right) != residual):
            raise ValueError("The residual integer-ticket totals are inconsistent")
        self._coupling_data = (
            denominator, overlap, residual,
            tuple(common), tuple(residual_left), tuple(residual_right),
        )
        return self._coupling_data

    def coupling_ticket_totals(self):
        """Return (D,W,R), with diagonal probability W/D and R=D-W."""
        return self._prepare_coupling()[:3]

    def _word_from_ticket(self, weighted_classes, ticket):
        for (a, b), per_word, mass in weighted_classes:
            if ticket < mass:
                # Every word in this class owns exactly per_word tickets.
                return self.unrank_class(a, b, ticket // per_word)
            ticket -= mass
        raise ValueError("An integer ticket is outside the weighted class table")

    def couple_from_tickets(self, first_ticket, residual_ticket=None):
        """Deterministically decode the exact maximal-coupling ticket map.

        The first ticket is uniform in [0,D).  If it lies below W, its common
        class and within-class rank determine a word returned twice.  Otherwise
        its offset in [0,R) determines the first residual output and an
        *independent* second ticket uniform in [0,R) determines the second.
        The second ticket is ignored in the common branch.

        This explicit decoder supports exhaustive finite probability checks;
        callers seeking a random draw should use maximal_coupling instead.
        """
        d, w, r, common, left, right = self._prepare_coupling()
        if not isinstance(first_ticket, int) or not 0 <= first_ticket < d:
            raise ValueError("The first coupling ticket is outside [0,D)")
        if first_ticket < w:
            word = self._word_from_ticket(common, first_ticket)
            return word, word
        if not isinstance(residual_ticket, int) or not 0 <= residual_ticket < r:
            raise ValueError("The residual coupling ticket is outside [0,R)")
        return (
            self._word_from_ticket(left, first_ticket - w),
            self._word_from_ticket(right, residual_ticket),
        )

    def maximal_coupling(self, rng=None):
        """Sample an exact maximal coupling using one or two integer draws.

        Counts, spectra and ranks are exact; randomization occurs only in
        uniform integer generation.  In the residual branch the second ticket
        must be independent of the first.  SystemRandom is used by default.
        """
        rng = rng or SystemRandom()
        d, w, r = self.coupling_ticket_totals()
        first = rng.randrange(d)
        second = rng.randrange(r) if first >= w else None
        return self.couple_from_tickets(first, second)
