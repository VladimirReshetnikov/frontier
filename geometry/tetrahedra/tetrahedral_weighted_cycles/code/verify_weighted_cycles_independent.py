#!/usr/bin/env python3
"""Independent exact finite-difference reconstruction of the Bernstein data.

This audits analytic/verify_weighted_cycles.py, replacing its coefficient
builder by an independently derived reconstruction from evaluations of the
homogeneous degree-four polynomial on an integer lattice. No third-party
packages are needed.
"""

from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from math import comb, factorial
from pathlib import Path
import sys


adjacent = Path(__file__).resolve().with_name("verify_weighted_cycles.py")
target = (Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else adjacent if adjacent.is_file()
          else Path(__file__).resolve().parents[1] / "analytic" / "verify_weighted_cycles.py")
spec = spec_from_file_location("weighted_cycles", target)
source = module_from_spec(spec)
spec.loader.exec_module(source)

original_coefficients = source.bernstein_numerators
sample_points = tuple(point for point in product(range(5), repeat=4)
                      if sum(point) <= 4)
if len(sample_points) != 70:
    raise ArithmeticError("incomplete integer lattice")
reconstruction = []
for alpha in source.MULTI_INDICES:
    terms = []
    for beta in product(*(range(degree + 1) for degree in alpha)):
        weight = (-1) ** (sum(alpha) - sum(beta))
        for a, b in zip(alpha, beta):
            weight *= comb(a, b)
        terms.append((beta, weight))
    divisor = 1
    for degree in alpha:
        divisor *= factorial(degree)
    reconstruction.append((terms, divisor))

checked_cells = 0


def independent_coefficients(pattern, vertices, unit):
    global checked_cells
    values = {}
    for lambdas in sample_points:
        # Homogenize all affine quantities. A_i is q times the linear
        # combination of depths; S is the sum of barycentric variables.
        s = sum(lambdas)
        a = [sum(lambdas[v] * vertices[v][i] for v in range(4))
             for i in range(4)]
        y = [[0] * 4 for _ in range(4)]
        for i in range(4):
            for j in range(4):
                if i == j:
                    continue
                level = pattern[4 * i + j]
                # Q=6q is deliberately twice the scale in the primary
                # verifier, avoiding any integer half in the formula.
                if level == 0:
                    y[i][j] = 6 * a[i] - 3 * unit * s + 6 * a[j]
                elif level == 1:
                    y[i][j] = 2 * a[i] + 2 * unit * s + 6 * a[j]
                elif level == 2:
                    y[i][j] = 7 * unit * s - 2 * a[i] + 6 * a[j]
                else:
                    raise ArithmeticError("invalid vertex label")
        value = -9 * (6 * unit * s) ** 4
        for m in range(4):
            i, j, k = tuple(index for index in range(4) if index != m)
            cycles = y[i][j] * y[j][k] * y[k][i] + y[i][k] * y[k][j] * y[j][i]
            value += (12 * unit * s - 6 * a[m]) * cycles
        values[lambdas] = value

    result = []
    for terms, divisor in reconstruction:
        numerator = sum(weight * values[point] for point, weight in terms)
        if numerator % divisor:
            raise ArithmeticError("finite-difference coefficient not integral")
        result.append(numerator // divisor)
    primary = original_coefficients(pattern, vertices, unit)
    if tuple(result) != tuple(16 * coefficient for coefficient in primary):
        raise ArithmeticError("independent coefficient reconstruction disagrees")
    checked_cells += 1
    return tuple(result)


if __name__ == "__main__":
    source.bernstein_numerators = independent_coefficients
    source.main()
    if checked_cells != 1974:
        raise ArithmeticError("wrong number of independently checked cells")
    print("INDEPENDENT FINITE-DIFFERENCE RECONSTRUCTION PASSED: 1,974 cells, 69,090 coefficients")
