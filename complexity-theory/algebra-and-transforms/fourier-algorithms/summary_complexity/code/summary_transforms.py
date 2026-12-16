"""Exact reference routines for grouped transforms with cached linear summaries.

The Walsh routine here is the classical butterfly algorithm.  It deliberately
does not claim to implement the imported asymptotically faster linear circuit.
All gate counts use one gate for a weighted sum of two available scalar values;
input access, fan-out, permutations, and scaled output readouts are free.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product
from math import comb, prod
from typing import Iterable, Mapping, Sequence


def _check_modulus(modulus: int | None) -> None:
    if modulus is not None and (modulus < 3 or modulus % 2 == 0):
        raise ValueError("Use an odd modulus >= 3, or None for integer arithmetic")


def _reduce(value: int, modulus: int | None) -> int:
    return value if modulus is None else value % modulus


def validate_groups(groups: Sequence[Sequence[int]], input_size: int) -> None:
    """Require a partition of all input coordinates into nonempty groups."""
    if not groups or any(not group for group in groups):
        raise ValueError("Groups must be nonempty and there must be at least one")
    coordinates = [coordinate for group in groups for coordinate in group]
    if sorted(coordinates) != list(range(input_size)):
        raise ValueError("Groups must partition precisely range(input_size)")


def retained_mass(weights: Sequence[int], budget: int) -> int:
    """Sum the group sizes left after caching the budget largest groups."""
    if any(weight <= 0 for weight in weights):
        raise ValueError("Group weights must be positive integers")
    if not 0 <= budget <= len(weights):
        raise ValueError("Summary budget is outside its valid range")
    return sum(sorted(weights, reverse=True)[budget:])


def heaviest_indices(weights: Sequence[int], budget: int) -> tuple[int, ...]:
    if any(weight <= 0 for weight in weights):
        raise ValueError("Group weights must be positive integers")
    if not 0 <= budget <= len(weights):
        raise ValueError("Summary budget is outside its valid range")
    return tuple(sorted(range(len(weights)), key=lambda i: (-weights[i], i))[:budget])


def cache_heaviest(
    values: Sequence[int], groups: Sequence[Sequence[int]], budget: int,
    modulus: int | None = None,
) -> dict[int, int]:
    """Prepare the free offline summaries used by the explicit upper bound.

    This function computes cached values for reference testing.  Its operations
    are offline and are not included in the online gate count.
    """
    _check_modulus(modulus)
    validate_groups(groups, len(values))
    indices = heaviest_indices([len(group) for group in groups], budget)
    return {
        group_index: _reduce(sum(values[i] for i in groups[group_index]), modulus)
        for group_index in indices
    }


def coordinate_owners(groups: Sequence[Sequence[int]], input_size: int) -> tuple[int, ...]:
    """Prepare fixed routing metadata for point updates of the group cache."""
    validate_groups(groups, input_size)
    owners = [0] * input_size
    for group_index, group in enumerate(groups):
        for coordinate in group:
            owners[coordinate] = group_index
    return tuple(owners)


def apply_point_increment(
    values: list[int], cached: dict[int, int], owners: Sequence[int],
    coordinate: int, increment: int, modulus: int | None = None,
) -> int:
    """Update one raw coordinate and maintain its cached group, if present.

    Return the number of *additional cache additions*, either zero or one.
    The raw-value update itself and access to fixed routing metadata are
    separate.  This routine is for the disjoint, unweighted group summaries.
    """
    _check_modulus(modulus)
    if len(owners) != len(values) or not 0 <= coordinate < len(values):
        raise ValueError("Invalid coordinate or routing metadata")
    values[coordinate] = _reduce(values[coordinate] + increment, modulus)
    group_index = owners[coordinate]
    if group_index in cached:
        cached[group_index] = _reduce(cached[group_index] + increment, modulus)
        return 1
    return 0


@dataclass(frozen=True)
class TransformResult:
    outputs: tuple[int, ...]
    group_sums: tuple[int, ...]
    aggregation_gates: int
    walsh_gates: int
    cached_groups: tuple[int, ...]
    residual_input_mass: int

    @property
    def total_gates(self) -> int:
        return self.aggregation_gates + self.walsh_gates


def grouped_walsh(
    values: Sequence[int], groups: Sequence[Sequence[int]], t: int,
    cached: Mapping[int, int] | None = None,
    modulus: int | None = None,
) -> TransformResult:
    """Apply I_J tensor Walsh_(2**t) after summing the input groups.

    The number of groups must be a positive multiple of 2**t.  A cached entry
    must equal its prescribed group sum.  This is a contract on supplied input;
    verifying it online would charge back the preprocessing being studied.

    The routine accepts t=0 as an algebraic boundary case.  The manuscript's
    E_res + H*sqrt(t) lower bound requires t>=1; it is not asserted for t=0.
    """
    _check_modulus(modulus)
    if t < 0:
        raise ValueError("t must be nonnegative")
    validate_groups(groups, len(values))
    block_size = 1 << t
    if len(groups) % block_size:
        raise ValueError("The number of groups must be divisible by 2**t")
    cached = {} if cached is None else dict(cached)
    if any(not 0 <= index < len(groups) for index in cached):
        raise ValueError("A cached group index is out of range")

    sums = []
    aggregation_gates = 0
    residual_input_mass = 0
    for index, group in enumerate(groups):
        if index in cached:
            sums.append(_reduce(cached[index], modulus))
            continue
        residual_input_mass += len(group)
        value = _reduce(values[group[0]], modulus)
        for coordinate in group[1:]:
            value = _reduce(value + values[coordinate], modulus)
            aggregation_gates += 1
        sums.append(value)

    outputs = list(sums)
    walsh_gates = 0
    for block_start in range(0, len(groups), block_size):
        half = 1
        while half < block_size:
            for chunk_start in range(block_start, block_start + block_size, 2 * half):
                for offset in range(half):
                    left = chunk_start + offset
                    right = left + half
                    a, b = outputs[left], outputs[right]
                    outputs[left] = _reduce(a + b, modulus)
                    outputs[right] = _reduce(a - b, modulus)
                    walsh_gates += 2
            half *= 2

    return TransformResult(
        outputs=tuple(outputs), group_sums=tuple(sums),
        aggregation_gates=aggregation_gates, walsh_gates=walsh_gates,
        cached_groups=tuple(sorted(cached)),
        residual_input_mass=residual_input_mass,
    )


def walsh_matrix(t: int) -> tuple[tuple[int, ...], ...]:
    if t < 0:
        raise ValueError("t must be nonnegative")
    size = 1 << t
    return tuple(
        tuple(-1 if (row & column).bit_count() % 2 else 1 for column in range(size))
        for row in range(size)
    )


def grouped_matrix(groups: Sequence[Sequence[int]], input_size: int, t: int) -> tuple[tuple[int, ...], ...]:
    """Materialize the full grouped matrix, only for small reference examples."""
    validate_groups(groups, input_size)
    kernel = walsh_matrix(t)
    size = len(kernel)
    if len(groups) % size:
        raise ValueError("The number of groups must be divisible by 2**t")
    rows = []
    for block_start in range(0, len(groups), size):
        for row in kernel:
            result = [0] * input_size
            for local_column, coefficient in enumerate(row):
                for coordinate in groups[block_start + local_column]:
                    result[coordinate] = coefficient
            rows.append(tuple(result))
    return tuple(rows)


def matvec(matrix: Sequence[Sequence[int]], values: Sequence[int], modulus: int | None = None) -> tuple[int, ...]:
    if any(len(row) != len(values) for row in matrix):
        raise ValueError("Matrix and vector dimensions do not agree")
    return tuple(_reduce(sum(a * b for a, b in zip(row, values)), modulus) for row in matrix)


def matmul(left: Sequence[Sequence[int]], right: Sequence[Sequence[int]], modulus: int | None = None) -> tuple[tuple[int, ...], ...]:
    """Small exact matrix reference, not an asymptotically fast backend."""
    if not left or not right or any(len(row) != len(right) for row in left):
        raise ValueError("Invalid or incompatible matrix dimensions")
    if any(len(row) != len(right[0]) for row in right):
        raise ValueError("Ragged matrix")
    columns = tuple(zip(*right))
    return tuple(tuple(_reduce(sum(a * b for a, b in zip(row, column)), modulus) for column in columns) for row in left)


def kronecker(left: Sequence[Sequence[int]], right: Sequence[Sequence[int]]) -> tuple[tuple[int, ...], ...]:
    return tuple(
        tuple(a * b for a in left_row for b in right_row)
        for left_row in left for right_row in right
    )


def tensor_power(matrix: Sequence[Sequence[int]], exponent: int) -> tuple[tuple[int, ...], ...]:
    if exponent < 0:
        raise ValueError("The tensor exponent must be nonnegative")
    result = ((1,),)
    for _ in range(exponent):
        result = kronecker(result, matrix)
    return result


C = ((1, 1, 0), (0, 0, 1))
V = ((1, 0), (0, 1), (1, 1))
U = ((1, 0), (0, 1), (1, 0))
BALANCED_A = ((1, 1, 0), (0, 1, 1), (1, 2, 1))
BALANCED_B = V
BALANCED_C = ((1, 1, 0), (0, 1, 1))


def duplication_kernel(d: int) -> tuple[tuple[int, ...], ...]:
    """Two-row kernel with d copies of e_0 followed by one copy of e_1."""
    if d < 1:
        raise ValueError("Duplication multiplicity must be positive")
    return ((1,) * d + (0,), (0,) * d + (1,))


def tensor_C_groups(s: int, t: int) -> tuple[tuple[int, ...], ...]:
    """Groups for P=C**tensor(s) tensor I_(2**t), for explicit small tests.

    A ternary input coordinate 0 or 1 maps to group label 0; coordinate 2
    maps to group label 1.  A label y has group size 2**(s-popcount(y)),
    repeated for each of the 2**t trailing Walsh coordinates.
    """
    return tensor_duplication_groups(s, t, d=2)


def tensor_duplication_groups(s: int, t: int, d: int) -> tuple[tuple[int, ...], ...]:
    """Explicit groups for C_d**tensor(s) tensor I_(2**t), for small tests."""
    if s < 0 or t < 0 or d < 1:
        raise ValueError("s and t must be nonnegative")
    size = 1 << t
    groups = [[] for _ in range(1 << (s + t))]
    for input_prefix, digits in enumerate(product(range(d + 1), repeat=s)):
        label = 0
        for digit in digits:
            label = (label << 1) | int(digit == d)
        for tail in range(size):
            groups[label * size + tail].append(input_prefix * size + tail)
    return tuple(tuple(group) for group in groups)


def binomial_weight_levels(s: int, t: int, d: int = 2) -> tuple[tuple[int, int], ...]:
    """Return (group weight, multiplicity) from largest to smallest weight."""
    if s < 0 or t < 0 or d < 1:
        raise ValueError("s,t must be nonnegative and d must be positive")
    return tuple((d ** (s - k), (1 << t) * comb(s, k)) for k in range(s + 1))


def binomial_retained_mass(s: int, t: int, budget: int, d: int = 2) -> int:
    """Evaluate the exact cache-residual mass in O(s) big-integer steps.

    This does not enumerate 2**(s+t) groups or (d+1)**s * 2**t raw inputs.
    """
    levels = binomial_weight_levels(s, t, d)
    groups = 1 << (s + t)
    if not 0 <= budget <= groups:
        raise ValueError("Summary budget is outside its valid range")
    mass = ((d + 1) ** s) * (1 << t)
    remaining = budget
    for weight, multiplicity in levels:
        used = min(remaining, multiplicity)
        mass -= used * weight
        remaining -= used
        if not remaining:
            break
    return mass


def apply_tensor_axis(
    values: Sequence[int], dimensions: Sequence[int], axis: int,
    matrix: Sequence[Sequence[int]], modulus: int | None = None,
) -> tuple[tuple[int, ...], tuple[int, ...], int]:
    """Apply one small matrix along one axis with an exact linear-gate count."""
    _check_modulus(modulus)
    if prod(dimensions) != len(values) or not 0 <= axis < len(dimensions):
        raise ValueError("Invalid tensor dimensions or axis")
    old_size = dimensions[axis]
    if not matrix or any(len(row) != old_size for row in matrix):
        raise ValueError("Invalid local matrix dimensions")
    stride = prod(dimensions[axis + 1:])
    prefixes = prod(dimensions[:axis])
    new_size = len(matrix)
    result = [0] * (prefixes * new_size * stride)
    gates = 0
    for prefix in range(prefixes):
        for suffix in range(stride):
            sources = [values[prefix * old_size * stride + column * stride + suffix] for column in range(old_size)]
            for row_index, row in enumerate(matrix):
                terms = [(coefficient, value) for coefficient, value in zip(row, sources) if _reduce(coefficient, modulus)]
                total = 0
                if terms:
                    coefficient, value = terms[0]
                    total = _reduce(coefficient * value, modulus)
                    for coefficient, value in terms[1:]:
                        total = _reduce(total + coefficient * value, modulus)
                        gates += 1
                result[prefix * new_size * stride + row_index * stride + suffix] = total
    new_dimensions = tuple(dimensions[:axis]) + (new_size,) + tuple(dimensions[axis + 1:])
    return tuple(result), new_dimensions, gates


@dataclass(frozen=True)
class BalancedTransformResult:
    outputs: tuple[int, ...]
    compression_gates: int
    walsh_gates: int
    expansion_gates: int

    @property
    def total_gates(self) -> int:
        return self.compression_gates + self.walsh_gates + self.expansion_gates


def balanced_tensor_transform(values: Sequence[int], s: int, t: int, modulus: int | None = None) -> BalancedTransformResult:
    """Apply A**tensor(s) tensor Walsh_(2**t) via A=B*C exactly.

    The balanced three-by-three kernel is
        A = [[1,1,0], [0,1,1], [1,2,1]],
        B = [[1,0], [0,1], [1,1]],
        C = [[1,1,0], [0,1,1]].
    Compression uses 2*(N-R) gates and expansion N-R gates.  The middle
    Walsh computation is again classical and uses R*t gates.
    """
    _check_modulus(modulus)
    if s < 0 or t < 0 or len(values) != (3 ** s) * (1 << t):
        raise ValueError("Invalid balanced tensor input dimensions")
    dimensions = (3,) * s + (1 << t,)
    current = tuple(values)
    compression_gates = 0
    for axis in range(s):
        current, dimensions, gates = apply_tensor_axis(current, dimensions, axis, BALANCED_C, modulus)
        compression_gates += gates
    rank = len(current)
    middle = grouped_walsh(current, tuple((index,) for index in range(rank)), t, modulus=modulus)
    current = middle.outputs
    expansion_gates = 0
    for axis in reversed(range(s)):
        current, dimensions, gates = apply_tensor_axis(current, dimensions, axis, BALANCED_B, modulus)
        expansion_gates += gates
    return BalancedTransformResult(current, compression_gates, middle.walsh_gates, expansion_gates)


def subcube_marginals(values: Sequence[int], m: int, modulus: int | None = None) -> tuple[dict[tuple[int, ...], int], int]:
    """All 3**m Boolean-subcube sums with exactly 3**m-2**m binary gates.

    A face coordinate is 0, 1, or 2, where 2 is the wildcard.  Only a
    nonsingleton face requires a gate; split its first wildcard into its
    two halves, which are memoized and reused.
    """
    _check_modulus(modulus)
    if m < 0 or len(values) != 1 << m:
        raise ValueError("There must be exactly 2**m input values")
    table: dict[tuple[int, ...], int] = {}
    gates = 0

    def evaluate(face: tuple[int, ...]) -> int:
        nonlocal gates
        if face in table:
            return table[face]
        if 2 not in face:
            index = 0
            for bit in face:
                index = (index << 1) | bit
            value = _reduce(values[index], modulus)
        else:
            axis = face.index(2)
            left = face[:axis] + (0,) + face[axis + 1:]
            right = face[:axis] + (1,) + face[axis + 1:]
            value = _reduce(evaluate(left) + evaluate(right), modulus)
            gates += 1
        table[face] = value
        return value

    for face in product(range(3), repeat=m):
        evaluate(face)
    return table, gates


def rref_subspaces(dimension: int, prime: int = 3) -> Iterable[tuple[tuple[int, ...], ...]]:
    """Enumerate every subspace of F_prime**dimension once by its RREF basis.

    Intended only for tiny dimensions.  The caller supplies a prime modulus.
    """
    from itertools import combinations

    if dimension < 0 or prime < 2:
        raise ValueError("Invalid dimension or prime")
    for rank in range(dimension + 1):
        for pivots in combinations(range(dimension), rank):
            nonpivots = [column for column in range(dimension) if column not in pivots]
            free = [(row, column) for row, pivot in enumerate(pivots) for column in nonpivots if column > pivot]
            for entries in product(range(prime), repeat=len(free)):
                basis = [[0] * dimension for _ in range(rank)]
                for row, pivot in enumerate(pivots):
                    basis[row][pivot] = 1
                for (row, column), value in zip(free, entries):
                    basis[row][column] = value
                yield tuple(tuple(row) for row in basis)


def in_rref_span(vector: Sequence[int], basis: Sequence[Sequence[int]], prime: int = 3) -> bool:
    remainder = [entry % prime for entry in vector]
    for row in basis:
        pivot = next(column for column, value in enumerate(row) if value % prime)
        coefficient = remainder[pivot]
        for column in range(len(remainder)):
            remainder[column] = (remainder[column] - coefficient * row[column]) % prime
    return not any(remainder)


def rank_mod(matrix: Sequence[Sequence[int]], prime: int = 3) -> int:
    if not matrix:
        return 0
    rows = [[value % prime for value in row] for row in matrix]
    rank = 0
    for column in range(len(rows[0])):
        pivot = next((row for row in range(rank, len(rows)) if rows[row][column]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inverse = pow(rows[rank][column], -1, prime)
        rows[rank] = [(inverse * value) % prime for value in rows[rank]]
        for row in range(len(rows)):
            if row != rank and rows[row][column]:
                factor = rows[row][column]
                rows[row] = [(a - factor * b) % prime for a, b in zip(rows[row], rows[rank])]
        rank += 1
        if rank == len(rows):
            break
    return rank


def projective_profile(matrix: Sequence[Sequence[int]], prime: int = 3) -> dict[str, int]:
    """Count nonzero columns, nonzero row classes, and rank over F_prime."""
    if not matrix:
        return {"nonzero_columns": 0, "projective_rows": 0, "rank": 0}
    columns = sum(any(row[column] % prime for row in matrix) for column in range(len(matrix[0])))
    row_classes = set()
    for row in matrix:
        pivot = next((value % prime for value in row if value % prime), None)
        if pivot is not None:
            inverse = pow(pivot, -1, prime)
            row_classes.add(tuple((value * inverse) % prime for value in row))
    return {"nonzero_columns": columns, "projective_rows": len(row_classes), "rank": rank_mod(matrix, prime)}
