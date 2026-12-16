"""Check the fixed-field scalarization and signed-table counting reductions.

Use the integral order Z[theta], theta=sqrt(2)+i, with
theta**4-2*theta**2+9=0. This is a reference calculation only.
"""
from itertools import product
from random import Random

DEGREE = 4
UNIT = (1, 0, 0, 0)
ZERO = (0, 0, 0, 0)


def multiply(a, b):
    work = [0] * 7
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            work[i+j] += ai*bj
    for i in range(6, 3, -1):
        value = work[i]
        work[i] = 0
        work[i-2] += 2*value
        work[i-4] -= 9*value
    return tuple(work[:4])


def power(a, exponent):
    result = UNIT
    while exponent:
        if exponent & 1:
            result = multiply(result, a)
        a = multiply(a, a)
        exponent >>= 1
    return result


BASIS = tuple(tuple(int(i==j) for i in range(4)) for j in range(4))
STRUCTURE = tuple(tuple(multiply(a,b) for b in BASIS) for a in BASIS)


def multiply_tree(vectors):
    if not vectors:
        return UNIT
    if len(vectors)==1:
        return tuple(vectors[0])
    mid = len(vectors)//2
    left, right = multiply_tree(vectors[:mid]), multiply_tree(vectors[mid:])
    # This is precisely contraction with a 3-index multiplication tensor.
    return tuple(sum(left[a]*right[b]*STRUCTURE[a][b][c]
                     for a in range(4) for b in range(4)) for c in range(4))


def expanded_basis_product(vectors):
    result = [0]*4
    for indices in product(range(4), repeat=len(vectors)):
        weight = 1
        exponent = 0
        for vector, index in zip(vectors, indices):
            weight *= vector[index]
            exponent += index
        basis_product = power(BASIS[1], exponent)
        for c in range(4):
            result[c] += weight*basis_product[c]
    return tuple(result)


def signed_table_value(bits, factors):
    total = 0
    for assignment in product((0,1), repeat=bits):
        term = 1
        for ports, table in factors:
            key = sum(assignment[p] << j for j,p in enumerate(ports))
            term *= table[key]
        total += term
    return total


def weight_witness_counts(bits, factors):
    counts = [0,0]
    for assignment in product((0,1), repeat=bits):
        entries = []
        for ports, table in factors:
            key = sum(assignment[p] << j for j,p in enumerate(ports))
            entries.append(table[key])
        parity = sum(c<0 for c in entries) % 2
        # Explicit local unsigned witnesses u < |c|; no witness for c=0.
        for _ in product(*(range(abs(c)) for c in entries)):
            counts[parity] += 1
    return tuple(counts)


def main():
    rng = Random(20261213)
    field_cases = 0
    for size in range(1,6):
        for _ in range(12):
            vectors = [tuple(rng.randrange(-3,4) for _ in range(4)) for _ in range(size)]
            assert multiply_tree(vectors) == expanded_basis_product(vectors)
            value = multiply_tree(vectors)
            precision = max(abs(x).bit_length() for x in value)+2
            modulus = 1 << precision
            reduced = tuple(x%modulus for x in value)
            decoded = tuple(x-modulus if x >= modulus//2 else x for x in reduced)
            assert decoded == value
            field_cases += 1
    weight_cases = 0
    for _ in range(160):
        bits = rng.randrange(1,6)
        factors = []
        for _ in range(rng.randrange(1,6)):
            ports = tuple(rng.sample(range(bits), rng.randrange(min(3,bits)+1)))
            table = tuple(rng.randrange(-2,3) for _ in range(1 << len(ports)))
            factors.append((ports,table))
        even, odd = weight_witness_counts(bits,factors)
        assert signed_table_value(bits,factors) == even-odd
        weight_cases += 1
    # Twelve times H's positive entry and T's nontrivial phase are integral.
    h12 = (0,5,0,-1)
    t12 = (-3,5,3,-1)
    assert multiply(h12,h12) == (72,0,0,0)
    assert power(t12,8) == tuple(12**8*x for x in UNIT)
    print(f'Fixed-field multiplication/scalarization cases: {field_cases}')
    print(f'Signed table/local-witness identities: {weight_cases}')
    print('Cleared H and T constants verified in the integral power basis.')
    print('All algebra checks passed; fast contraction is an external theorem.')


if __name__ == '__main__':
    main()
