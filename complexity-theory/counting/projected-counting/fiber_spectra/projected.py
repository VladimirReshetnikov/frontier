"""Projected counts and lexicographic indexing through collision moments.

Plug in an exact ordinary model counter through the 'counter' argument.
The default counter is exhaustive DPLL and is only a reference implementation.
"""

from random import SystemRandom
from cnf import compile_replicas, count_models
from moments import reconstruct, count_filtered


class ProjectedCounter:
    def __init__(self, formula, visible, counter=count_models):
        self.formula = formula
        self.visible = tuple(visible)
        self.counter = counter
        self.cache = {}
        self.oracle_calls = 0
        self.spectrum = reconstruct(lambda j: self.moment(j))

    def moment(self, order, prefix=()):
        prefix = tuple(prefix)
        if len(prefix) > len(self.visible) or any(bit not in (0, 1) for bit in prefix):
            raise ValueError("invalid output prefix")
        key = (order, prefix)
        if key not in self.cache:
            query = compile_replicas(self.formula, self.visible, order, prefix)
            self.cache[key] = self.counter(query)
            self.oracle_calls += 1
        return self.cache[key]

    def count(self, prefix=()):
        prefix = tuple(prefix)
        if len(prefix) > len(self.visible) or any(x not in (0, 1) for x in prefix):
            raise ValueError("invalid output prefix")
        return count_filtered(self.spectrum, lambda j: self.moment(j, prefix))

    def unrank(self, rank):
        """Return the zero-based rank-th distinct visible assignment."""
        if not isinstance(rank, int) or not 0 <= rank < self.spectrum.image_size:
            raise ValueError("rank outside projected solution set")
        prefix = ()
        for _ in self.visible:
            left = self.count(prefix + (0,))
            if rank < left:
                prefix += (0,)
            else:
                rank -= left
                prefix += (1,)
        return prefix

    def rank(self, assignment):
        """Return its lexicographic rank; reject assignments outside the image."""
        assignment = tuple(assignment)
        if len(assignment) != len(self.visible) or self.count(assignment) != 1:
            raise ValueError("not a projected solution")
        prefix, answer = (), 0
        for bit in assignment:
            if bit:
                answer += self.count(prefix + (0,))
            prefix += (bit,)
        return answer

    def sample(self, rng=None):
        """Exactly uniform image sample using an exact uniform random integer."""
        if self.spectrum.image_size == 0:
            raise ValueError("empty image")
        rng = rng or SystemRandom()
        return self.unrank(rng.randrange(self.spectrum.image_size))

