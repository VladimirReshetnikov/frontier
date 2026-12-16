"""Check the stationary reduction, dynamical null stress and release-code counting.

Run with Python 3 and SymPy. All checks use exact algebra or integer counting
apart from the final comparison with the analytic upper bound.
"""
import itertools
import math

import sympy as sp


def check_spherical_geometry():
    t, r = sp.symbols("t r", real=True, positive=True)
    mu, length = sp.symbols("mu L", positive=True)
    v = sp.Function("v")(t, r)
    coords = (t, r)
    base = sp.Matrix([[v**2 - 1, v], [v, 1]])
    inverse = base.inv()
    for sign in (-1, 1):
        k = sp.Matrix([1, -v + sign])
        assert sp.simplify((k.T * base * k)[0]) == 0
        # In (t,r) coordinates Hess(r)_ab = -Gamma^r_ab.
        hess = sp.zeros(2)
        for a, b in itertools.product(range(2), repeat=2):
            hess[a, b] = -sum(
                inverse[1, c] * (
                    sp.diff(base[b, c], coords[a])
                    + sp.diff(base[a, c], coords[b])
                    - sp.diff(base[a, b], coords[c])
                ) / 2 for c in range(2)
            )
        assert sp.simplify((k.T * hess * k)[0] + sp.diff(v, t)) == 0
    mass = mu * r**3 / sp.sqrt(r**6 + 4 * mu**2 * length**4 + length**6)
    f = 1 - 2 * mass / r
    assert sp.simplify(sp.diff(r * f, r) - 1 + 2 * sp.diff(mass, r)) == 0
    assert sp.simplify(r*sp.diff(f, r, 2) + 2*sp.diff(f, r) + 2*sp.diff(mass, r, 2)) == 0
    print("Both radial null contractions and the stationary action equations passed.")


def check_release_words(bit_count):
    energies = set()
    words = set()
    for values in itertools.product((0, 1), repeat=bit_count):
        occupied = []
        for index, bit in enumerate(values):
            j = 4 * index + 1
            occupied.extend((j, j + 3) if bit == 0 else (j + 1, j + 2))
        words.add(tuple(occupied))
        energies.add(sum(occupied))
    assert len(words) == 2**bit_count
    assert energies == {4 * bit_count**2 + bit_count}


def check_partition_bound():
    cutoff = 80
    for lanes in (1, 2, 4):
        counts = [1] + [0] * cutoff
        for _ in range(lanes):
            for j in range(1, cutoff + 1):
                for n in range(j, cutoff + 1):
                    counts[n] += counts[n - j]
        cumulative = 0
        for n, multiplicity in enumerate(counts):
            cumulative += multiplicity
            # In mode-index units E*T=2*pi*n.
            assert math.log(cumulative) <= math.pi * math.sqrt(2 * lanes * n / 3) + 1e-12
    print("Equal-energy words and the integrated Fock-space capacity bound passed.")


if __name__ == "__main__":
    check_spherical_geometry()
    for bits in range(9):
        check_release_words(bits)
    check_partition_bound()
