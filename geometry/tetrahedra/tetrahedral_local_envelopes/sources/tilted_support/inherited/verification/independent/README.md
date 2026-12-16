# Independent selected-case verifier

This program independently evaluates the continuous depth/contact reduction
for the target theta=163/100 and retained depth D=16929/8192. The default
parameters are frozen to that target; optional arguments select an exact
alternative within the checked arithmetic range.

## Implementation differences

- Endpoint scale Q=2^19 instead of the primary checker's Q=2^20.
- Row vertices come from intersections of two-dimensional half-planes after
  eliminating one row coordinate. The primary checker solves three-dimensional
  systems by Cramer's rule.
- Depth/order contraction continues to a fixed point. The initial safe depth
  upper bound is 5/4, derived from the one-contact corner cap.
- The affine objective is expanded from the lower depth endpoints. Remaining
  depth is allocated to the smallest coefficients subject to capacities.
- Reflected mixed-volume budgets are evaluated as separate positive terms,
  rounding each upward. This can add at most two endpoint-scale units to a
  face budget compared with a single common-denominator ceiling.
- The original corner cap theta is retained alongside the reflected cap.
- An exact, unrounded interval lower bound for the transported original
  defect is checked before polygon construction.
- Pure defects also use the independent lower-endpoint objective on the 16
  corners of the selected row-coordinate ranges. Pure corner inequalities
  are checked on triples of row vertices.

The four minimum-value bins are (-infinity,1/8], [1/8,1/4], [1/4,3/8],
and [3/8,infinity). The program also retains the geometric interval bounds
for each selected minimum. These are necessary inequalities and may make
its tree smaller than the primary tree. Closed boundaries cover ties.

## Build and run

From this directory:

    g++ -O3 -std=c++17 verify_budget_independent_fast.cpp -o verify_budget_independent_fast
    ./verify_budget_independent_fast 42 43
    ./verify_budget_independent_fast 124 125

For arbitrary-precision integer polynomial arithmetic:

    g++ -O3 -std=c++17 -DUSE_GMP verify_budget_independent_fast.cpp -lgmpxx -lgmp -o verify_budget_independent_fast_gmp
    ./verify_budget_independent_fast_gmp 124 125

The optional full argument list is:

    first_case end_case theta_n theta_d retained_depth_n depth_d gap_depth_n

Cases form a half-open range in [0,125). The full theorem requires all
125 cases; a selected range alone is not a complete independent proof.
The primary archive contains the complete main forest. This independent
engine is supplied as a second implementation and for the separately
recorded selected-case/GMP cross-checks.

`ARITHMETIC_AUDIT.md` bounds all admitted native polynomial expressions.
No floating-point operation is used for a mathematical acceptance decision.
The program throws on an unresolved leaf, invalid parameter, or accounting
mismatch and returns nonzero.

The previous evaluator is retained as `verify_budget_independent.cpp`. It
iterates over row tuples and updates all surviving candidates. The optimized
evaluator iterates over candidates and caches exact row data lazily. One
candidate must still pass every tuple; the logical predicate is unchanged.
The selected-case record checker compares every native node/leaf/split count
between these two sources, and then compares native/GMP counts for the
optimized source. An interrupted previous GMP log is not a verification.
