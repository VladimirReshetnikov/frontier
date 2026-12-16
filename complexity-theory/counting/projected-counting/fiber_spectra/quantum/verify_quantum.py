"""Finite exact checks of support reconstruction, not a fast simulator."""
from itertools import product
from random import Random
from fractions import Fraction

from moments import positive_indicator, evaluate, restricted_count, support_residual
from quantum import Q2, CQ2, probabilities, moment_oracle, real_path_gaps


def check_distribution(ps):
    oracle = moment_oracle(ps)
    result = positive_indicator(oracle)
    expected = len({p for p in ps if p != 0})
    assert result.distinct == expected
    assert result.count == sum(p != 0 for p in ps)
    assert max(result.queried) == 2*expected+1
    assert support_residual(result.coefficients, oracle) == 0
    for p in ps:
        assert evaluate(result.coefficients, p) == (1 if p != 0 else 0)
    restrictions = 0
    for bit in range(len(ps).bit_length()-1):
        for state in (0, 1):
            observed = restricted_count(result.coefficients, moment_oracle(ps, {bit: state}))
            actual = sum(p != 0 and ((x >> bit)&1) == state for x, p in enumerate(ps))
            assert observed == actual
            restrictions += 1
    return restrictions


def observed_bits(value, ports):
    return sum(((value >> port) & 1) << index for index, port in enumerate(ports))


def check_partial_replicas(qubits, gates, paths, hadamards):
    """Independently trace garbage within each ket/bra pair only.

    There are two independent density-matrix replicas. Their measured bits
    must all agree, while the garbage of the first pair need not equal the
    garbage of the second pair. This tests the distinction explicitly.
    """
    checked = strict = 0
    full = probabilities(qubits, gates)
    full_collision = sum((p*p for p in full), Q2())
    for measured in ((0, 2), (1,), ()):
        garbage = tuple(port for port in range(qubits) if port not in measured)
        total = 0
        for a, b, c, d in product(paths, repeat=4):
            visible = [observed_bits(path[0], measured) for path in (a, b, c, d)]
            hidden = [observed_bits(path[0], garbage) for path in (a, b, c, d)]
            if (visible[0] == visible[1] == visible[2] == visible[3]
                    and hidden[0] == hidden[1] and hidden[2] == hidden[3]):
                total += a[1]*b[1]*c[1]*d[1]
        marginal = probabilities(qubits, gates, measured)
        collision = sum((p*p for p in marginal), Q2())
        assert total == collision * (1 << (2 * hadamards))
        strict += collision != full_collision
        checked += 1
    return checked, strict


def truth_table_oracle(state, truth, input_bits, target):
    """Explicit reversible truth-table permutation for tiny reference checks.

    This evaluates (x,b,a) -> (x,b xor F(x),a). It is a truth-table reference,
    not a claimed efficient synthesis of a large truth table into gates.
    """
    output = [CQ2() for _ in state]
    for basis, amplitude in enumerate(state):
        x = basis & ((1 << input_bits) - 1)
        destination = basis ^ (truth[x] << target)
        output[destination] = amplitude
    return output


def check_two_level_hardness():
    """Verify uniform x; compute F; controlled H; uncompute F.

    All Boolean functions on up to three input bits are checked. The clean
    function-output qubit is retained in the state and tested to be zero.
    """
    checked = 0
    root_half = Q2(0, Fraction(1, 2))
    for bits in range(4):
        size = 1 << bits
        function_bit, fresh_bit = bits, bits + 1
        for table in range(1 << size):
            truth = tuple((table >> x) & 1 for x in range(size))
            state = [CQ2() for _ in range(1 << (bits + 2))]
            for x in range(size):
                state[x] = CQ2(root_half ** bits)
            state = truth_table_oracle(state, truth, bits, function_bit)
            # Controlled H on the fresh zero qubit, controlled by F(x).
            for basis in range(len(state)):
                if ((basis >> function_bit) & 1) and not ((basis >> fresh_bit) & 1):
                    other = basis | (1 << fresh_bit)
                    a, b = state[basis], state[other]
                    state[basis] = (a+b)*root_half
                    state[other] = (a-b)*root_half
            state = truth_table_oracle(state, truth, bits, function_bit)
            assert all(amplitude == CQ2() for basis, amplitude in enumerate(state)
                       if (basis >> function_bit) & 1)
            assert sum((amplitude.norm_squared() for amplitude in state), Q2()) == 1
            ps = tuple(state[x | (a << fresh_bit)].norm_squared()
                       for a in (0, 1) for x in range(size))
            for a in (0, 1):
                for x in range(size):
                    expected = (Q2(Fraction(1, 2 * size)) if truth[x]
                                else Q2(Fraction(1, size)) if a == 0 else Q2())
                    assert ps[x | (a << bits)] == expected
            assert len({p for p in ps if p != 0}) <= 2
            result = positive_indicator(moment_oracle(ps))
            assert result.count == size + sum(truth)
            assert support_residual(result.coefficients, moment_oracle(ps)) == 0
            checked += 1
    return checked


def main():
    circuits = restrictions = path_checks = replica_checks = 0
    partial_replica_checks = strict_garbage_checks = 0
    single = [('H',0),('T',0),('X',0),('Z',0)]
    for length in range(5):
        for gates in product(single, repeat=length):
            restrictions += check_distribution(probabilities(1, gates))
            circuits += 1
    rng = Random(80389)
    library = [('H',0),('H',1),('T',0),('T',1),('X',2),('CX',0,1),
               ('CX',1,2),('CCX',0,1,2),('CZ',0,2),('CH',1,2)]
    for _ in range(60):
        gates = [rng.choice(library) for _ in range(9)]
        for measured in [(0,1,2),(0,2),(1,),()]:
            restrictions += check_distribution(probabilities(3, gates, measured))
            circuits += 1
    real = [('H',0),('H',1),('Z',1),('CX',0,1),('CCX',0,1,2)]
    for _ in range(45):
        gates = [rng.choice(real) for _ in range(5)]
        gaps, h, paths = real_path_gaps(3,gates)
        ps = probabilities(3,gates)
        assert all(ps[x] == Q2(gaps[x]**2)/(1 << h) for x in range(8))
        path_checks += 1
        # Independent ordered path-pair count, retaining signs and repetitions.
        total = sum(sa*sb for (xa,sa),(xb,sb) in product(paths, repeat=2) if xa==xb)
        assert total == sum(g*g for g in gaps) == (1 << h)
        replica_checks += 1
        # Use four paths only on modest path spaces.
        if len(paths) <= 8:
            total4 = sum(a[1]*b[1]*c[1]*d[1]
                         for a,b,c,d in product(paths, repeat=4)
                         if a[0]==b[0]==c[0]==d[0])
            assert total4 == sum(g**4 for g in gaps)
            replica_checks += 1
            checked, strict = check_partial_replicas(3, gates, paths, h)
            partial_replica_checks += checked
            strict_garbage_checks += strict
    # An explicit case with two independent garbage values rules out the
    # erroneous variant that also identifies garbage across the replicas.
    gates = [('H', 0), ('H', 2)]
    _, h, paths = real_path_gaps(3, gates)
    checked, strict = check_partial_replicas(3, gates, paths, h)
    assert strict > 0
    partial_replica_checks += checked
    strict_garbage_checks += strict
    hardness_checks = check_two_level_hardness()
    demo = [('H',0),('T',0),('H',0),('CH',0,1)]
    ps = probabilities(2,demo)
    result = positive_indicator(moment_oracle(ps))
    assert result.distinct == 2 and result.count == 3
    assert moment_oracle(ps)(2).b != 0
    print(f'Exact algebraic distributions checked: {circuits}')
    print(f'Restricted support identities checked: {restrictions}')
    print(f'Independent real path/state comparisons: {path_checks}')
    print(f'Signed replica identities checked: {replica_checks}')
    print(f'Partial-measurement signed replica identities checked: {partial_replica_checks}')
    print(f'Strict traced-garbage comparisons checked: {strict_garbage_checks}')
    print(f'Two-level support hardness truth tables checked: {hardness_checks}')
    print('Irrational-moment demo probabilities: '+', '.join(str(x) for x in ps))
    print('Irrational-moment demo indicator: '+', '.join(str(x) for x in result.coefficients))
    print('Irrational-moment demo support: '+str(result.count))
    print('All quantum checks passed (reference oracles use exhaustive simulation).')


if __name__ == '__main__':
    main()
