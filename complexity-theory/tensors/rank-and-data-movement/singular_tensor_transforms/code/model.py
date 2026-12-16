"""Exact, small-instance reference circuits for singular tensor transforms.

Only the Python standard library is used.  This is a verification compiler,
not an implementation of the imported fast Fourier circuit theorem.
Matrices are lists of rows.  Tensor coordinates use row-major order.
"""

from dataclasses import dataclass
from fractions import Fraction
from math import prod


@dataclass(frozen=True)
class Field:
    """Rationals (p=None) or a caller-supplied prime field F_p."""

    p: int | None = None

    def scalar(self, value):
        if self.p is None:
            return Fraction(value)
        if isinstance(value, Fraction):
            return value.numerator * pow(value.denominator, -1, self.p) % self.p
        return int(value) % self.p

    def add(self, a, b):
        return self.scalar(a + b)

    def neg(self, a):
        return self.scalar(-a)

    def mul(self, a, b):
        return self.scalar(a * b)

    def inv(self, a):
        a = self.scalar(a)
        if not a:
            raise ZeroDivisionError("zero has no inverse")
        return Fraction(1, 1) / a if self.p is None else pow(a, -1, self.p)

    def matrix(self, rows):
        rows = [[self.scalar(x) for x in row] for row in rows]
        if not rows or not rows[0] or any(len(r) != len(rows[0]) for r in rows):
            raise ValueError("matrices must be nonempty and rectangular")
        return rows


def shape(a):
    return len(a), len(a[0])


def eye(n, field):
    return [[field.scalar(i == j) for j in range(n)] for i in range(n)]


def transpose(a):
    return [list(row) for row in zip(*a)]


def matmul(a, b, field):
    m, k = shape(a)
    k2, n = shape(b)
    if k != k2:
        raise ValueError("matrix multiplication shape mismatch")
    out = [[field.scalar(0) for _ in range(n)] for _ in range(m)]
    for i in range(m):
        for t in range(k):
            if a[i][t]:
                for j in range(n):
                    out[i][j] = field.add(out[i][j], field.mul(a[i][t], b[t][j]))
    return out


def kron(a, b, field):
    return [
        [field.mul(x, y) for x in ar for y in br]
        for ar in a for br in b
    ]


def tensor(matrices, field):
    out = [[field.scalar(1)]]
    for a in matrices:
        out = kron(out, a, field)
    return out


def rref(a, field):
    a = [row[:] for row in a]
    m, n = shape(a)
    pivots = []
    row = 0
    for col in range(n):
        pivot = next((i for i in range(row, m) if a[i][col]), None)
        if pivot is None:
            continue
        a[row], a[pivot] = a[pivot], a[row]
        inverse = field.inv(a[row][col])
        a[row] = [field.mul(x, inverse) for x in a[row]]
        for i in range(m):
            if i != row and a[i][col]:
                multiplier = a[i][col]
                a[i] = [field.add(x, field.neg(field.mul(multiplier, y)))
                        for x, y in zip(a[i], a[row])]
        pivots.append(col)
        row += 1
        if row == m:
            break
    return a, pivots


def rank(a, field):
    return len(rref(a, field)[1])


def inverse(a, field):
    n, m = shape(a)
    if n != m:
        raise ValueError("inverse requires a square matrix")
    aug = [row[:] + ident for row, ident in zip(a, eye(n, field))]
    rr, pivots = rref(aug, field)
    if pivots[:n] != list(range(n)):
        raise ValueError("singular matrix")
    return [row[n:] for row in rr]


def active_columns(a):
    return sum(any(row[j] for row in a) for j in range(len(a[0])))


def projective_column_classes(a, field):
    """Lists of nonzero proportional columns; zero columns are excluded."""
    classes = {}
    for j in range(len(a[0])):
        column = [row[j] for row in a]
        first = next((x for x in column if x), None)
        if first is None:
            continue
        normalized = tuple(field.mul(x, field.inv(first)) for x in column)
        classes.setdefault(normalized, []).append(j)
    return list(classes.values())


@dataclass
class RankFactor:
    """A=B C, with D B=I and C E=I, hence D A E=I."""

    A: list
    B: list
    C: list
    D: list
    E: list

    @property
    def q(self):
        return len(self.A)

    @property
    def r(self):
        return len(self.C)


def rank_factor(a, field):
    q, q2 = shape(a)
    if q != q2:
        raise ValueError("local factors must be square")
    columns = rref(a, field)[1]
    r = len(columns)
    if not r:
        raise ValueError("rank zero is outside the theorem")
    b = [[row[j] for j in columns] for row in a]
    selected_rows = rref(transpose(b), field)[1]
    square = [b[i][:] for i in selected_rows]
    sinv = inverse(square, field)
    d = [[field.scalar(0) for _ in range(q)] for _ in range(r)]
    for i in range(r):
        for j, source in enumerate(selected_rows):
            d[i][source] = sinv[i][j]
    c = matmul(d, a, field)
    selected_columns = rref(c, field)[1]
    square_c = [[row[j] for j in selected_columns] for row in c]
    cinv = inverse(square_c, field)
    e = [[field.scalar(0) for _ in range(r)] for _ in range(q)]
    for i, source in enumerate(selected_columns):
        e[source] = cinv[i][:]
    return RankFactor(a, b, c, d, e)


@dataclass(frozen=True)
class Ref:
    """A free scaled readout; wire=None denotes zero."""

    wire: int | None
    coefficient: object


@dataclass(frozen=True)
class Gate:
    left: int
    right: int
    left_coefficient: object
    right_coefficient: object


class Circuit:
    """Binary weighted gates and free scaled single-wire readouts."""

    def __init__(self, ninputs, field):
        self.ninputs = ninputs
        self.field = field
        self.gates = []
        self.outputs = [Ref(i, field.scalar(1)) for i in range(ninputs)]

    @property
    def size(self):
        return len(self.gates)

    def gate(self, left, right, a, b):
        limit = self.ninputs + self.size
        if not (0 <= left < limit and 0 <= right < limit):
            raise ValueError("gate references a future wire")
        self.gates.append(Gate(left, right, self.field.scalar(a), self.field.scalar(b)))
        return Ref(limit, self.field.scalar(1))

    def combine(self, refs, coefficients):
        terms = []
        for ref, coeff in zip(refs, coefficients):
            coeff = self.field.mul(ref.coefficient, coeff)
            if ref.wire is not None and coeff:
                terms.append(Ref(ref.wire, coeff))
        if not terms:
            return Ref(None, self.field.scalar(0))
        current = terms[0]
        for term in terms[1:]:
            current = self.gate(current.wire, term.wire,
                                current.coefficient, term.coefficient)
        return current

    def apply_axis(self, refs, dims, axis, matrix):
        """Apply a matrix on one tensor axis and return (readouts, new_dims)."""
        out_size, in_size = shape(matrix)
        if dims[axis] != in_size or len(refs) != prod(dims):
            raise ValueError("axis dimensions disagree")
        prefix, suffix = prod(dims[:axis]), prod(dims[axis + 1:])
        result = []
        for pre in range(prefix):
            for row in matrix:
                for post in range(suffix):
                    inputs = [refs[(pre * in_size + col) * suffix + post]
                              for col in range(in_size)]
                    result.append(self.combine(inputs, row))
        dims = dims[:]
        dims[axis] = out_size
        return result, dims

    def evaluate(self, x):
        if len(x) != self.ninputs:
            raise ValueError("wrong input length")
        values = [self.field.scalar(y) for y in x]
        for g in self.gates:
            values.append(self.field.add(
                self.field.mul(g.left_coefficient, values[g.left]),
                self.field.mul(g.right_coefficient, values[g.right])))
        return [self.field.scalar(0) if ref.wire is None else
                self.field.mul(ref.coefficient, values[ref.wire])
                for ref in self.outputs]

    def matrix(self):
        columns = []
        for i in range(self.ninputs):
            x = [self.field.scalar(j == i) for j in range(self.ninputs)]
            columns.append(self.evaluate(x))
        return transpose(columns)


def delete_input(circuit, deleted):
    """Substitute one input by zero, removing gates that become free readouts.

    For a nonzero column proportional to a remaining column, the theorem
    predicts a saving of at least one gate. Other deletions never increase size.
    """
    if not 0 <= deleted < circuit.ninputs or circuit.ninputs <= 1:
        raise ValueError("deletion needs a valid input and a nonempty remaining domain")
    field = circuit.field
    result = Circuit(circuit.ninputs - 1, field)
    refs = []
    for i in range(circuit.ninputs):
        refs.append(Ref(None, field.scalar(0)) if i == deleted else
                    Ref(i - (i > deleted), field.scalar(1)))
    for gate in circuit.gates:
        refs.append(result.combine([refs[gate.left], refs[gate.right]],
                                   [gate.left_coefficient, gate.right_coefficient]))
    result.outputs = [Ref(None, field.scalar(0)) if ref.wire is None else
                      result.combine([refs[ref.wire]], [ref.coefficient])
                      for ref in circuit.outputs]
    return result


def compile_projective_lift(matrix, field):
    """Aggregate each projective column class, then reuse proportional rows.

    The reduced matrix is evaluated by a dense method with row reuse. This
    gives an explicit finite witness for the exact column-elimination lemma.
    It does not find a minimum circuit for the reduced matrix.
    """
    classes = projective_column_classes(matrix, field)
    reps = [group[0] for group in classes]
    circuit = Circuit(len(matrix[0]), field)
    inputs = circuit.outputs[:]
    aggregates = []
    for group in classes:
        rep = group[0]
        pivot = next(i for i, row in enumerate(matrix) if row[rep])
        coefficients = [field.mul(matrix[pivot][j], field.inv(matrix[pivot][rep]))
                        for j in group]
        aggregates.append(circuit.combine([inputs[j] for j in group], coefficients))
    aggregation_size = circuit.size
    memo = {}
    outputs = []
    for row in matrix:
        reduced = [row[j] for j in reps]
        first = next((x for x in reduced if x), None)
        if first is None:
            outputs.append(Ref(None, field.scalar(0)))
            continue
        normalized = tuple(field.mul(x, field.inv(first)) for x in reduced)
        if normalized not in memo:
            memo[normalized] = circuit.combine(aggregates, normalized)
        outputs.append(circuit.combine([memo[normalized]], [first]))
    circuit.outputs = outputs
    return circuit, {"active_columns": sum(map(len, classes)),
                     "column_classes": len(classes), "aggregation": aggregation_size,
                     "reduced": circuit.size - aggregation_size}


def compile_axes(initial_dims, operations, field):
    circuit = Circuit(prod(initial_dims), field)
    refs = circuit.outputs
    dims = initial_dims[:]
    for axis, matrix in operations:
        refs, dims = circuit.apply_axis(refs, dims, axis, matrix)
    circuit.outputs = refs
    return circuit, dims


def compile_transform(factors, core, order, field):
    """Compress, apply the ordinary dense core, then expand in reverse order."""
    n, n2 = shape(core)
    if n != n2:
        raise ValueError("the verified core must be square")
    dims = [f.q for f in factors] + [n]
    circuit = Circuit(prod(dims), field)
    refs = circuit.outputs
    for i in order:
        refs, dims = circuit.apply_axis(refs, dims, i, factors[i].C)
    compression = circuit.size
    refs, dims = circuit.apply_axis(refs, dims, len(factors), core)
    core_gates = circuit.size - compression
    for i in reversed(order):
        refs, dims = circuit.apply_axis(refs, dims, i, factors[i].B)
    expansion = circuit.size - compression - core_gates
    circuit.outputs = refs
    return circuit, {"compression": compression, "core": core_gates,
                     "expansion": expansion}


def compile_adapters(factors, n, order, field):
    """Return E: reduced->full and D: full->reduced for the reverse sandwich."""
    e, _ = compile_axes([f.r for f in factors] + [n],
                        [(i, factors[i].E) for i in reversed(order)], field)
    d, _ = compile_axes([f.q for f in factors] + [n],
                        [(i, factors[i].D) for i in order], field)
    return e, d


def schedule_bound(pairs, n, order):
    """The exact shape-based bound W_pi; pairs are (q_i,r_i)."""
    big_n = n * prod(q for q, _ in pairs)
    current = big_n
    compression = expansion = 0
    for i in order:
        q, r = pairs[i]
        assert current % q == 0
        compression += current // q * r * (q - 1)
        expansion += current * (r - 1)
        current = current // q * r
    prefix = Fraction(1)
    series = Fraction(0)
    for i in order:
        q, r = pairs[i]
        rho = Fraction(r, q)
        series += prefix * (2 * r - 1 - rho)
        prefix *= rho
    assert series * big_n == compression + expansion
    return {"N": big_n, "R": current, "compression": compression,
            "expansion": expansion, "total": compression + expansion}


def schedule_key(pair):
    q, r = pair
    return Fraction((2 * r - 1) * q - r, q - r)


def optimal_order(pairs):
    return sorted(range(len(pairs)), key=lambda i: (schedule_key(pairs[i]), i))


def finite_fourier(n, field, inverse_transform=False):
    """Ordinary cyclic DFT matrix over F_p; requires n|(p-1)."""
    if field.p is None or (field.p - 1) % n:
        raise ValueError("the requested prime field does not split the transform")
    p = field.p
    divisors = [d for d in range(1, n) if n % d == 0]
    omega = next((a for a in range(1, p) if pow(a, n, p) == 1 and
                  all(pow(a, d, p) != 1 for d in divisors)), None)
    if omega is None:
        raise ValueError("primitive root not found")
    sign = -1 if inverse_transform else 1
    scalar = field.inv(n) if inverse_transform else field.scalar(1)
    return [[field.mul(scalar, pow(omega, (sign * i * j) % n, p))
             for j in range(n)] for i in range(n)]
