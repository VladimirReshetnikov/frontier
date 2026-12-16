"""Parsimonious replica compiler and an exact counter for small experiments.

The counter here is ordinary exhaustive DPLL, not the imported subexponential
#SAT algorithm.  The compiler is the reduction used in the paper.
Variables are numbered from 1.  A literal is a nonzero signed integer.
"""

from dataclasses import dataclass
from functools import lru_cache
from itertools import product


@dataclass(frozen=True)
class CNF:
    nvars: int
    clauses: tuple

    def __post_init__(self):
        if self.nvars < 0:
            raise ValueError("negative variable count")
        for clause in self.clauses:
            if any(lit == 0 or abs(lit) > self.nvars for lit in clause):
                raise ValueError("literal outside the declared variable range")

    def accepts(self, assignment):
        if len(assignment) != self.nvars:
            raise ValueError("wrong assignment length")
        return all(any(bool(assignment[abs(lit)-1]) == (lit > 0)
                       for lit in clause) for clause in self.clauses)

    def dimacs(self):
        rows = [f"p cnf {self.nvars} {len(self.clauses)}"]
        rows += [" ".join(map(str, clause)) + " 0" for clause in self.clauses]
        return "\n".join(rows) + "\n"


def _normalize(clauses):
    result = set()
    for clause in clauses:
        c = set(clause)
        if any(-v in c for v in c):
            continue
        result.add(tuple(sorted(c)))
    return tuple(sorted(result))


def count_models(formula):
    """Exact DPLL with free-variable accounting; intended for small checks."""
    @lru_cache(maxsize=None)
    def count(clauses, free):
        if () in clauses:
            return 0
        if not clauses:
            return 1 << len(free)
        units = [c[0] for c in clauses if len(c) == 1]
        var = abs(units[0]) if units else abs(min(clauses, key=len)[0])
        rest = tuple(v for v in free if v != var)
        choices = (units[0] > 0,) if units else (False, True)
        total = 0
        for value in choices:
            lit = var if value else -var
            reduced = [tuple(x for x in c if x != -lit)
                       for c in clauses if lit not in c]
            total += count(_normalize(reduced), rest)
        return total
    return count(_normalize(formula.clauses), tuple(range(1, formula.nvars+1)))


def restrict_prefix(formula, prefix):
    """Substitute leading variables, removing them without adding clauses.

    The remaining variables are renumbered consecutively.  Each satisfying
    assignment is an extension of the one fixed prefix, so no power-of-two
    factor belongs to the removed variables.  Other unused variables remain.
    """
    prefix = tuple(prefix)
    if len(prefix) > formula.nvars or any(bit not in (0, 1) for bit in prefix):
        raise ValueError("invalid prefix")
    fixed = len(prefix)
    clauses = []
    for clause in formula.clauses:
        if any(abs(lit) <= fixed and bool(prefix[abs(lit)-1]) == (lit > 0)
               for lit in clause):
            continue
        clauses.append(tuple((1 if lit > 0 else -1) * (abs(lit)-fixed)
                             for lit in clause if abs(lit) > fixed))
    return CNF(formula.nvars-fixed, tuple(clauses))


def compile_replicas(formula, visible, order, prefix=()):
    """Compile sum_x a_x**order, with an optional visible prefix restriction.

    Visible-only clauses occur once.  Only hidden variables and clauses that
    mention them are replicated.  Declared unused variables are retained.
    """
    visible = tuple(visible)
    if order < 1 or len(prefix) > len(visible) or any(bit not in (0, 1) for bit in prefix):
        raise ValueError("invalid replica order or prefix")
    if len(set(visible)) != len(visible) or not set(visible) <= set(range(1, formula.nvars+1)):
        raise ValueError("invalid visible variables")
    vmap = {v: i+1 for i, v in enumerate(visible)}
    hidden = tuple(v for v in range(1, formula.nvars+1) if v not in vmap)
    hmap = {v: i for i, v in enumerate(hidden)}
    nv, nh = len(visible), len(hidden)
    clauses = []
    for clause in formula.clauses:
        copies = (0,) if all(abs(lit) in vmap for lit in clause) else range(order)
        for j in copies:
            out = []
            for lit in clause:
                v = abs(lit)
                new = vmap[v] if v in vmap else nv + j*nh + hmap[v] + 1
                out.append(new if lit > 0 else -new)
            clauses.append(tuple(out))
    return restrict_prefix(CNF(nv + order*nh, tuple(clauses)), prefix)


def compile_mixed(left, left_visible, i, right, right_visible, j, prefix=()):
    """Compile mixed collision moments of two relations with a shared output."""
    left_visible, right_visible = tuple(left_visible), tuple(right_visible)
    nv = len(left_visible)
    if len(right_visible) != nv or i < 0 or j < 0 or i+j == 0:
        raise ValueError("invalid mixed replica request")
    if len(prefix) > nv or any(bit not in (0, 1) for bit in prefix):
        raise ValueError("invalid prefix")
    clauses = []
    offset = nv
    for formula, visible, order in ((left, left_visible, i), (right, right_visible, j)):
        if order == 0:
            continue
        part = compile_replicas(formula, visible, order)
        for clause in part.clauses:
            clauses.append(tuple((1 if lit > 0 else -1) *
                                 (abs(lit) if abs(lit) <= nv else offset + abs(lit)-nv)
                                 for lit in clause))
        offset += part.nvars - nv
    return restrict_prefix(CNF(offset, tuple(clauses)), prefix)


def fiber_counts(formula, visible):
    """Independent direct enumeration for validation, including zero fibers."""
    visible = tuple(visible)
    counts = {x: 0 for x in product((0, 1), repeat=len(visible))}
    for assignment in product((0, 1), repeat=formula.nvars):
        if formula.accepts(assignment):
            counts[tuple(assignment[v-1] for v in visible)] += 1
    return counts


class CircuitBuilder:
    """Tiny Boolean circuit builder with uniquely extending width-3 gates."""
    def __init__(self, inputs):
        self.nvars = inputs
        self.clauses = []

    def fresh(self):
        self.nvars += 1
        return self.nvars

    def and_gate(self, a, b):
        c = self.fresh()
        self.clauses.extend(((-a, -b, c), (a, -c), (b, -c)))
        return c

    def xor_gate(self, a, b):
        c = self.fresh()
        self.clauses.extend(((a, b, -c), (a, -b, c), (-a, b, c), (-a, -b, -c)))
        return c

    def not_gate(self, a):
        c = self.fresh()
        self.clauses.extend(((a, c), (-a, -c)))
        return c

    def formula(self):
        return CNF(self.nvars, tuple(self.clauses))

