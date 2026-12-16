# Frozen geometry certificate

The frozen file `second_depth_certificate.json` uses

- beta = 13/5;
- e = 69/1000, Gamma = 2069/1000;
- theta = 8139434/4959375;
- global contact cap = 1109467/500000;
- scalar coordinate barriers ell = 31/50 and u = 8/5.

There are 29 closed largest-depth intervals `[n/40,(n+1)/40]`, n=20,...,48. The first seven intervals are unsplit; the other 22 use the two closed cases determined by their rational second-depth threshold. The result is 51 deficit boxes, with 94 distinct rational dual certificates. Some duals are reused across cases; the count is of distinct complete rational parameter records, not the number of replay calls.

## New mathematical ingredients

1. The common contact floor is retained as a function of actual L: `(L-2B-theta)_+`.
2. When the second-largest depth is at most s, every row has the stronger floor `(L-B-s-theta)_+`, and the deepest row has a smaller upper cap and additional floors from its other depths.
3. When the second-largest depth is at least s, two distinct tilted rows have certified improved diagonals.
4. Every retained floor is nonnegative, nondecreasing, and 1-Lipschitz in L. Evaluating it at Lstar is legitimate because the endpoint-weight correction is `(0,Delta-eta,eta)` with `0<=eta<=Delta`; its reciprocal cost is at most `Delta/ell`.
5. The convex dual retains the positive logarithmic term in its L derivative, replacing the older sufficient condition mu<ell.

The complete mathematical derivations are in `second_depth_sections.tex` and `dual_sections.tex`. `geometry_parameters.tex` prints all 51 exact deficit boxes. All displayed diagonal and deficit decimals there are exact, not floating-point estimates.

## Exact checks completed

Both `second_depth.py` and `check_second_depth_independent.py` accept the frozen certificate. The independent implementation imports no primary-verifier code or numerical discovery code. It independently reconstructs cap extrema, floor endpoints, closed case coverage, scalar barrier ratios, convex tangent corrections, dual margins, and conversion to deficit boxes.

Exact Fraction comparisons certify:

- every dual contradiction margin exceeds 3/10^7;
- every strengthened L-monotonicity margin exceeds 16/25;
- the lower scalar barrier has margin greater than 3/1000;
- the upper scalar barrier has margin greater than 3/100;
- `Mglobal^2-3theta = 385743081/132250000000000 > 0`.

Receipts are `second_depth_primary.json` and `second_depth_independent.json`.

## Reproduction

With ordinary Python 3, from this directory:

```sh
python3 second_depth.py second_depth_certificate.json
python3 check_second_depth_independent.py second_depth_certificate.json
```

Required standard-library-only files are `contact_partition.py`, `second_depth.py`, `check_partition_independent.py`, and `check_second_depth_independent.py`.

The optional `generate_partition.py` and `generate_second_depth.py` use SciPy to discover tangent points. Their numerical output is never accepted without the exact rational checks. The final thresholds are in `final_thresholds.json`; this is reproducibility data, not an additional mathematical assumption.

## Boundary of this receipt

This receipt establishes the geometric and scalar-dual premises of all 51 boxes. The row-envelope and amplification certificate is a separate component. The finite contact theorem and reflected transfer are separate components as well. No claim about their completion follows from this receipt alone.
