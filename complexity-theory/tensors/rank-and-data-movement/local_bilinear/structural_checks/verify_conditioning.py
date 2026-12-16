#!/usr/bin/env python3
"""Exact finite checks for state and edge conditioning in bilinear transforms.

Python standard library only.  No fast asymptotic tensor-rank engine is
implemented here.  These checks validate the structural reductions and the
binary-encoding lower-transfer identity by exhaustive finite enumeration.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
import random


COUNTS = Counter()


def check(name, actual, expected):
    if actual != expected:
        raise AssertionError(f"{name}: actual={actual!r}; expected={expected!r}")
    COUNTS[name] += 1


def words(d, n):
    return list(product(range(d), repeat=n))


def compositions(n):
    if n == 0:
        return [()]
    result = []
    for mask in range(1 << (n - 1)):
        lengths, current = [], 1
        for j in range(n - 1):
            if mask & (1 << j):
                lengths.append(current)
                current = 1
            else:
                current += 1
        result.append(tuple(lengths + [current]))
    return result


class Machine:
    """Sparse rational weighted automaton, with one transition per triple."""

    def __init__(self, d, q, transitions, initial, final):
        self.d, self.q = d, q
        self.transitions = transitions
        self.initial = tuple(map(F, initial))
        self.final = tuple(map(F, final))
        self.block_cache = {}

    @classmethod
    def from_dense(cls, d, matrices, initial, final):
        q = len(initial)
        sparse = {}
        for label, matrix in matrices.items():
            sparse[label] = tuple(
                tuple((j, F(value)) for j, value in enumerate(row) if value)
                for row in matrix
            )
        return cls(d, q, sparse, initial, final)

    def propagate(self, letter_word, initial):
        row = {i: F(v) for i, v in enumerate(initial) if v}
        for label in letter_word:
            nxt = {}
            for src, value in row.items():
                for dst, coefficient in self.transitions[label][src]:
                    nxt[dst] = nxt.get(dst, F(0)) + value * coefficient
            row = {i: v for i, v in nxt.items() if v}
        return row

    def value(self, letter_word):
        row = self.propagate(letter_word, self.initial)
        return sum((v * self.final[i] for i, v in row.items()), F(0))

    def block_matrix(self, letter_word):
        letter_word = tuple(letter_word)
        if letter_word not in self.block_cache:
            rows = []
            for s in range(self.q):
                initial = [0] * self.q
                initial[s] = 1
                values = self.propagate(letter_word, initial)
                rows.append(tuple(values.get(t, F(0)) for t in range(self.q)))
            self.block_cache[letter_word] = tuple(rows)
        return self.block_cache[letter_word]

    def conditioned(self, letter_word, lengths):
        if sum(lengths) != len(letter_word):
            raise ValueError("block lengths must partition the word")
        if not lengths:
            return sum((a * b for a, b in zip(self.initial, self.final)), F(0))
        factors, offset = [], 0
        for length in lengths:
            factors.append(self.block_matrix(letter_word[offset:offset + length]))
            offset += length
        answer = F(0)
        # This explicitly enumerates boundary states, independently of the
        # matrix/vector chaining in value().  End states are included too.
        for boundary in product(range(self.q), repeat=len(factors) + 1):
            term = self.initial[boundary[0]] * self.final[boundary[-1]]
            for j, table in enumerate(factors):
                term *= table[boundary[j]][boundary[j + 1]]
            answer += term
        return answer


def triple_word(x, y, z):
    return tuple(zip(x, y, z))


def bilinear_transform(d, n, a, b, kernel):
    domain = words(d, n)
    result = []
    for z in domain:
        total = F(0)
        for i, x in enumerate(domain):
            if not a[i]:
                continue
            for j, y in enumerate(domain):
                if b[j]:
                    total += a[i] * b[j] * kernel(x, y, z)
        result.append(total)
    return result


def exhaustive_signed_state_checks():
    # All 2x2 matrices over {-1,0,1}; all ordered partitions through length 5.
    # Alphabet size 1 isolates and exhausts the state-conditioning identity.
    for entries in product((-1, 0, 1), repeat=4):
        matrix = [entries[:2], entries[2:]]
        machine = Machine.from_dense(1, {(0, 0, 0): matrix}, (1, 0), (1, 1))
        for n in range(6):
            letter_word = ((0, 0, 0),) * n
            expected = machine.value(letter_word)
            for partition in compositions(n):
                check("exhaustive_signed_matrix_block_identity",
                      machine.conditioned(letter_word, partition), expected)


def exhaustive_nondeterministic_checks():
    # Two 0/1 transition matrices, selected by x XOR y XOR z, give 256
    # machines.  Exhaust all 64 triples of length-two binary words.
    labels = list(product((0, 1), repeat=3))
    matrices = [tuple((e[:2], e[2:])) for e in product((0, 1), repeat=4)]
    for first, second in product(matrices, repeat=2):
        tables = {label: (first if sum(label) % 2 == 0 else second)
                  for label in labels}
        machine = Machine.from_dense(2, tables, (1, 0), (1, 1))
        for x, y, z in product(words(2, 2), repeat=3):
            letter_word = triple_word(x, y, z)
            check("exhaustive_binary_nondeterministic_block_identity",
                  machine.conditioned(letter_word, (1, 1)),
                  machine.value(letter_word))


def random_fraction(rng):
    return F(rng.randrange(-3, 4), rng.randrange(1, 4))


def seeded_full_transform_checks():
    rng = random.Random(20261213)
    specs = [(2, 1, (1,)), (2, 2, (1, 1)), (3, 2, (1, 1)),
             (2, 3, (1, 2)), (3, 3, (2, 1)), (2, 3, (1, 1, 1)),
             (2, 4, (2, 2)), (2, 4, (1, 2, 1))]
    for q, n, partition in specs:
        tables = {label: [[random_fraction(rng) for _ in range(q)]
                          for _ in range(q)]
                  for label in product((0, 1), repeat=3)}
        initial = [random_fraction(rng) for _ in range(q)]
        final = [random_fraction(rng) for _ in range(q)]
        machine = Machine.from_dense(2, tables, initial, final)
        a = [random_fraction(rng) for _ in range(2 ** n)]
        b = [random_fraction(rng) for _ in range(2 ** n)]
        direct = bilinear_transform(2, n, a, b,
                                    lambda x, y, z: machine.value(triple_word(x, y, z)))
        blocked = bilinear_transform(
            2, n, a, b,
            lambda x, y, z: machine.conditioned(triple_word(x, y, z), partition))
        check("seeded_signed_rational_complete_transform", blocked, direct)
        for actual, expected in zip(blocked, direct):
            check("seeded_transform_output_coordinate", actual, expected)


def inhomogeneous_palette_checks():
    # Three different position types; the boundary factors are formed from
    # the correct ordered substring of the supplied type word.
    rng = random.Random(771261213)
    q, n = 2, 3
    palette = [{label: tuple(tuple(random_fraction(rng) for _ in range(q))
                             for _ in range(q))
                for label in product((0, 1), repeat=3)} for _ in range(3)]
    schedule = (2, 0, 1)
    initial, final = (F(1), F(-1, 2)), (F(2, 3), F(1))

    def direct(label_word):
        row = initial
        for position, label in enumerate(label_word):
            matrix = palette[schedule[position]][label]
            row = tuple(sum((row[i] * matrix[i][j] for i in range(q)), F(0))
                        for j in range(q))
        return sum((row[j] * final[j] for j in range(q)), F(0))

    def conditioned(label_word, lengths):
        offset, block_tables = 0, []
        for length in lengths:
            table = [[F(0) for _ in range(q)] for _ in range(q)]
            # Enumerate internal state paths explicitly instead of chaining.
            for states in product(range(q), repeat=length + 1):
                weight = F(1)
                for j in range(length):
                    matrix = palette[schedule[offset + j]][label_word[offset + j]]
                    weight *= matrix[states[j]][states[j + 1]]
                table[states[0]][states[-1]] += weight
            block_tables.append(table)
            offset += length
        answer = F(0)
        for boundary in product(range(q), repeat=len(lengths) + 1):
            term = initial[boundary[0]] * final[boundary[-1]]
            for j, table in enumerate(block_tables):
                term *= table[boundary[j]][boundary[j + 1]]
            answer += term
        return answer

    for label_word in product(list(product((0, 1), repeat=3)), repeat=n):
        for partition in compositions(n):
            check("inhomogeneous_finite_palette_identity",
                  conditioned(label_word, partition), direct(label_word))


class GraphKernel:
    """A small port-ordered tensor network with three external legs per site."""

    def __init__(self, n, edges, q, tables):
        self.n, self.edges, self.q, self.tables = n, tuple(edges), q, tables
        self.incident = [tuple(e for e, endpoints in enumerate(edges) if v in endpoints)
                         for v in range(n)]

    def factor(self, v, x, y, z, edge_states):
        key = (x[v], y[v], z[v]) + tuple(edge_states[e] for e in self.incident[v])
        return self.tables[v][key]

    def direct(self, x, y, z):
        total = F(0)
        for states in product(range(self.q), repeat=len(self.edges)):
            term = F(1)
            for v in range(self.n):
                term *= self.factor(v, x, y, z, states)
            total += term
        return total

    def conditioned(self, x, y, z, blocks):
        flattened = [v for block in blocks for v in block]
        if sorted(flattened) != list(range(self.n)):
            raise ValueError("blocks must partition vertices")
        owner = {v: j for j, block in enumerate(blocks) for v in block}
        cross = [e for e, (u, v) in enumerate(self.edges) if owner[u] != owner[v]]
        internal = [[e for e, (u, v) in enumerate(self.edges)
                     if owner[u] == owner[v] == j]
                    for j in range(len(blocks))]
        total = F(0)
        for cross_values in product(range(self.q), repeat=len(cross)):
            known = dict(zip(cross, cross_values))
            product_of_blocks = F(1)
            for j, block in enumerate(blocks):
                subtotal = F(0)
                for local_values in product(range(self.q), repeat=len(internal[j])):
                    states = dict(known)
                    states.update(zip(internal[j], local_values))
                    term = F(1)
                    for v in block:
                        term *= self.factor(v, x, y, z, states)
                    subtotal += term
                product_of_blocks *= subtotal
            total += product_of_blocks
        return total


def make_graph(rng, n, edges, q=2, rational=True):
    tables = []
    for v in range(n):
        degree = sum(v in edge for edge in edges)
        table = {}
        for abc in product((0, 1), repeat=3):
            for states in product(range(q), repeat=degree):
                table[abc + states] = (random_fraction(rng) if rational
                                       else F(rng.randrange(-2, 3)))
        tables.append(table)
    return GraphKernel(n, edges, q, tables)


def graph_conditioning_checks():
    rng = random.Random(12561213)
    kernel_specs = [
        (1, (), ((0,),)),
        (2, ((0, 1),), ((0,), (1,))),
        (2, ((0, 1), (0, 1)), ((0,), (1,))),  # Parallel edges have distinct ports.
        (3, ((0, 1), (1, 2)), ((0, 1), (2,))),
        (3, ((0, 1), (1, 2), (2, 0)), ((0, 2), (1,))),
        (3, ((0, 1),), ((0, 2), (1,))),      # Isolated vertex in a block.
    ]
    for n, edges, blocks in kernel_specs:
        network = make_graph(rng, n, edges)
        for x, y, z in product(words(2, n), repeat=3):
            check("graph_kernel_edge_conditioning",
                  network.conditioned(x, y, z, blocks), network.direct(x, y, z))

    # Full arrays on four sites exercise accumulation over all x,y,z.
    transform_specs = [
        (((0, 1), (1, 2), (2, 3)), ((0, 1), (2, 3))),
        (((0, 1), (1, 2), (2, 3), (3, 0)), ((0, 1), (2, 3))),
        (((0, 1), (0, 2), (0, 3)), ((0, 1), (2,), (3,))),
    ]
    for edges, blocks in transform_specs:
        network = make_graph(rng, 4, edges, rational=False)
        a = [F(rng.randrange(-3, 4)) for _ in range(16)]
        b = [F(rng.randrange(-3, 4)) for _ in range(16)]
        direct = bilinear_transform(2, 4, a, b, network.direct)
        blocked = bilinear_transform(
            2, 4, a, b, lambda x, y, z: network.conditioned(x, y, z, blocks))
        check("graph_complete_bilinear_transform", blocked, direct)
        for actual, expected in zip(blocked, direct):
            check("graph_transform_output_coordinate", actual, expected)


def digits(number, base, length):
    result = [0] * length
    for i in reversed(range(length)):
        number, result[i] = divmod(number, base)
    if number:
        raise ValueError("number does not fit")
    return tuple(result)


def encode_tensor_as_binary_machine(base_tensor, d, tensor_power=1):
    """Pad T^tensor_power to 2^L and read each L-bit triple block.

    A state stores three prefixes of a block.  A completed block resets to
    the root with the exact rational table entry as its transition weight.
    No accepting path exists at a non-block-boundary length.
    """
    dimension = d ** tensor_power
    block_length = (dimension - 1).bit_length()
    states = [(0, 0, 0, 0)]
    for length in range(1, block_length):
        states.extend((length, x, y, z)
                      for x, y, z in product(range(1 << length), repeat=3))
    state_index = {state: i for i, state in enumerate(states)}

    def padded_entry(x, y, z):
        if max(x, y, z) >= dimension:
            return F(0)
        term = F(1)
        for a, b, c in zip(digits(x, d, tensor_power),
                           digits(y, d, tensor_power),
                           digits(z, d, tensor_power)):
            term *= base_tensor[(a, b, c)]
        return term

    transitions = {}
    for a, b, c in product((0, 1), repeat=3):
        rows = []
        for length, x, y, z in states:
            nx, ny, nz = 2 * x + a, 2 * y + b, 2 * z + c
            if length + 1 == block_length:
                value = padded_entry(nx, ny, nz)
                rows.append(((0, value),) if value else ())
            else:
                rows.append(((state_index[(length + 1, nx, ny, nz)], F(1)),))
        transitions[(a, b, c)] = tuple(rows)
    initial = [0] * len(states)
    initial[0] = 1
    return (Machine(2, len(states), transitions, initial, initial),
            block_length, padded_entry)


def binary_encoding_checks():
    rng = random.Random(33912026)
    # Non-power-of-two alphabet requires actual zero padding.
    for d, power, block_repetitions in [(3, 1, (1, 2)), (2, 2, (1, 2))]:
        base_tensor = {label: random_fraction(rng)
                       for label in product(range(d), repeat=3)}
        machine, block_length, entry = encode_tensor_as_binary_machine(base_tensor, d, power)
        for repeats in block_repetitions:
            n = repeats * block_length
            for x, y, z in product(words(2, n), repeat=3):
                expected = F(1)
                for start in range(0, n, block_length):
                    indices = []
                    for w in (x, y, z):
                        value = 0
                        for bit in w[start:start + block_length]:
                            value = 2 * value + bit
                        indices.append(value)
                    expected *= entry(*indices)
                check("binary_tensor_power_padding_identity",
                      machine.value(triple_word(x, y, z)), expected)
        for n in (1, 3):
            if n % block_length:
                for label_word in product(list(product((0, 1), repeat=3)), repeat=n):
                    check("binary_nonboundary_rejection", machine.value(label_word), F(0))

    # A 3x3x3 tensor squared pads dimension 9 to 16: test all legal and
    # padded indices once (4096 cases), without constructing a dense 585^2 table.
    d, power = 3, 2
    base_tensor = {label: random_fraction(rng)
                   for label in product(range(d), repeat=3)}
    machine, length, entry = encode_tensor_as_binary_machine(base_tensor, d, power)
    check("binary_large_prefix_state_count", machine.q, 1 + 8 + 64 + 512)
    for x, y, z in product(range(1 << length), repeat=3):
        label_word = triple_word(digits(x, 2, length), digits(y, 2, length),
                                 digits(z, 2, length))
        check("binary_higher_power_padding_identity", machine.value(label_word), entry(x, y, z))

    # Verify the actual bilinear restriction, not just individual entries.
    d = 3
    base_tensor = {label: random_fraction(rng)
                   for label in product(range(d), repeat=3)}
    machine, length, _ = encode_tensor_as_binary_machine(base_tensor, d, 1)
    original_a = [random_fraction(rng) for _ in range(d ** 2)]
    original_b = [random_fraction(rng) for _ in range(d ** 2)]
    encoded_a, encoded_b = [F(0)] * 16, [F(0)] * 16
    locations = [4 * x + y for x, y in words(d, 2)]
    for i, location in enumerate(locations):
        encoded_a[location], encoded_b[location] = original_a[i], original_b[i]

    def original_kernel(x, y, z):
        return base_tensor[(x[0], y[0], z[0])] * base_tensor[(x[1], y[1], z[1])]

    original_result = bilinear_transform(d, 2, original_a, original_b, original_kernel)
    encoded_result = bilinear_transform(
        2, 4, encoded_a, encoded_b,
        lambda x, y, z: machine.value(triple_word(x, y, z)))
    expected = [F(0)] * 16
    for i, location in enumerate(locations):
        expected[location] = original_result[i]
    check("binary_lower_transfer_complete_transform", encoded_result, expected)
    for actual, wanted in zip(encoded_result, expected):
        check("binary_lower_transfer_output_coordinate", actual, wanted)


def mutation_and_semantics_checks():
    labels = list(product((0, 1), repeat=3))
    e01, e10 = ((0, 1), (0, 0)), ((0, 0), (1, 0))
    tables = {label: ((0, 0), (0, 0)) for label in labels}
    tables[(0, 0, 0)], tables[(1, 0, 0)] = e01, e10
    machine = Machine.from_dense(2, tables, (1, 0), (1, 0))
    letter_word = ((0, 0, 0), (1, 0, 0))
    check("mutation_missing_boundary_sum_is_detected", machine.value(letter_word), F(1))
    wrong = (machine.block_matrix(letter_word[:1])[0][0]
             * machine.block_matrix(letter_word[1:])[0][0])
    check("mutation_missing_boundary_sum_wrong_result", wrong, F(0))
    check("mutation_reversing_block_order_wrong_result", machine.value(tuple(reversed(letter_word))), F(0))

    # Counting runs is different from Booleanizing the accepted relation.
    all_one = {label: ((1, 1), (1, 1)) for label in labels}
    machine = Machine.from_dense(2, all_one, (1, 0), (1, 1))
    a = b = [F(1)] * 4
    counted = bilinear_transform(2, 2, a, b,
                                lambda x, y, z: machine.value(triple_word(x, y, z)))
    booleanized = bilinear_transform(
        2, 2, a, b, lambda x, y, z: F(bool(machine.value(triple_word(x, y, z)))))
    check("nondeterministic_run_count_example", counted, [F(64)] * 4)
    check("boolean_acceptance_example", booleanized, [F(16)] * 4)
    return {"input_arrays": [1, 1, 1, 1], "word_length": 2,
            "number_of_states": 2, "runs_per_triple_word": 4,
            "path_counting_output": [64] * 4,
            "boolean_acceptance_output": [16] * 4}


def main():
    exhaustive_signed_state_checks()
    exhaustive_nondeterministic_checks()
    seeded_full_transform_checks()
    inhomogeneous_palette_checks()
    graph_conditioning_checks()
    binary_encoding_checks()
    example = mutation_and_semantics_checks()
    print("Exact structural verification: PASS")
    print("Arithmetic: fractions.Fraction; no floating-point comparisons.")
    print("Randomness: fixed seeds 20261213, 771261213, 12561213, 33912026.")
    print("Scope: conditioning/encoding identities; no asymptotic rank engine or formal proof.")
    print()
    for name, count in sorted(COUNTS.items()):
        print(f"{name}: {count}")
    print(f"TOTAL EXACT ASSERTIONS: {sum(COUNTS.values())}")
    print()
    print("Path-counting versus Boolean-acceptance example:")
    print(json.dumps(example, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
