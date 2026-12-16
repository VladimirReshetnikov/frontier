# Exact audit of the optimized verifier

## Sources

Original fast2 evaluator:

- `code/variants/verify_bins_fast2_5.cpp`
- SHA-256 `15df5abc331ace0664af3e79e7abfb15695d5c53ccc6c8e5bdf4b1f6b18af6bd`

Optimized evaluator audited here:

- `code/variants/verify_lazy_bound5.cpp`
- SHA-256 `ed0684f2b0d4aa67e21be72171a2069cc81fef45ad3f3f7fd9808907b0f44339`

Frozen complete-run source:

- `code/verify_contacts.cpp`
- SHA-256 `2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b`

A direct textual diff confirms that the frozen source differs from the
optimized evaluator only in its opening status comment and in raising the
fail-closed node cap from two million to twenty million. No acceptance
predicate, subdivision, candidate, or arithmetic expression changes.

## Candidate quantifiers and lazy data

The mathematical acceptance condition is

    there exists a fixed candidate c such that
    for every row-vertex tuple v, the exact affine-depth minimum is >= 0.

The old implementation scans tuples and removes candidates at their first
failure. The new implementation scans candidates and rejects each one at
its first failing tuple. These are exactly the same quantified condition.
It returns the first candidate in the same ordering that passes all tuples,
so even the diagnostic `defgood` choice is preserved.

The cached tuple order is identical to the old four nested loops. The last
row index varies fastest. Recovering four indices by repeated remainders
and divisions gives the usual mixed-radix ordering. All row vectors are
nonempty before this stage; their sizes are fixed throughout the call.
The cache is always a prefix of the complete tuple sequence and only
appends the next item when its index is requested. There is no skipping,
rounding, or reuse across boxes.

The cached corner residuals, matching coordinate sums, and defect residual
at upper depth endpoints use the same integer expressions as the old
program. The fourth corner does not depend on the last row. `last_c3` is
initialized by the first append (whose last-row index is zero), retained
while that index increases, and recomputed whenever the last-row index
returns to zero. Hence it always belongs to the current first-three-row
triple.

A vector reallocation cannot invalidate a live reference: the new datum is
appended before the current reference is obtained, and another append does
not occur until that iteration and its reference have ended. Row vectors
and candidate vectors are not mutated during the scan.

## Cheap lower bounds before exact minimization

At a tuple, let the expression be

    value + sum_i delta_i * coefficient_i,

where delta_i >= 0 and their sum is `slack`. Then it is at least

    value + slack * min_i(coefficient_i).

If this lower bound is nonnegative, the exact minimum is nonnegative, so
skipping its capacity-constrained greedy calculation cannot change the
answer. If the lower bound is negative, the original exact greedy
calculation still runs and determines acceptance. Zero slack and signed
coefficients are handled without exception.

The pure-defect shortcut is the same argument with coefficients
`-FD*S*y_i`: its lower bound is

    value - FD*S*slack*max_i(y_i).

Again only a known nonnegative exact minimum is skipped. No new region is
accepted by an unproved numerical approximation.

## Consequence for the search tree

Outer row polygons, depth contraction, fixed candidates, their ordering,
all value bins, split selection, and empty-region handling are unchanged.
Therefore, before encountering a node cap, both implementations return the
same result at every node and traverse the same tree. The complete node,
leaf, split, maximum-depth, and defect-leaf counts must agree.

The completed case-124 benchmark at theta=163/100, D=G=16929/8192 agrees
in every count: 27,717 nodes; 16,983 proof leaves; 25 empty leaves;
6,002 binary, 3,116 ternary, and 1,591 quaternary splits; 7,077 defect
leaves; maximum depth 26. The optimized recorded runtime was 20.745 seconds.
This benchmark corroborates the logical equivalence but is not a substitute
for the complete forest.

## Signed-128 arithmetic of the new shortcuts

The following bound is for the advertised parameter set and CLI arguments,
not arbitrary exploratory command-line parameters. Put Q=2^20, S=6Q,
FD=10^6. Contracted depths have 0<=l_i<=h_i<=DQ<3Q; accepted row vertices
have 0<=y_ij<4S. Each matching has at most two edges; each participating
row contributes one coordinate. All k_i<=3, all mu<=16, and CN<FD.

The existing support budget is less than 4, so its cubed integer target is
at most 64*S^3. Corner values are at most 128*S^3. Thus, for the scaled
corner residual d_i,

    |d_i| <= 3456*S^3.

Consequently the affine coefficient in the main evaluator is bounded by

    |coefficient_i| <= 12096*FD*S^3.

The initial value has absolute value at most

    159408*FD*Q*S^3,

and 0<=slack<9Q. Both the new shortcut and every partial sum in the old
greedy calculation therefore have absolute value at most

    268272*FD*Q*S^3
      = 70053324655605652358663453540352000000
      < 2^126 < 2^127.

This includes the addition of the initial value to the shortcut term.
The pure-defect shortcut and its intermediate additions are bounded by

    117*FD*Q*S^2
      = 4856105377404039462912000000 < 2^93.

The explicit integer comparisons are saved in
`verification/audits/optimized_arithmetic_bound.json`. This <2^126 bound is a
safe replacement for any tighter earlier stated bound that omitted the new
shortcut. Signed 128-bit values have magnitude capacity at least 2^127-1.

The other calculations are unchanged: budget endpoint numerators are below
2^116 for these constants; cap-generation expressions are below 2^70;
Cramer's-rule and interval endpoints fit signed 64-bit arithmetic. The
row-vertex systems have at most eight inequalities, so the tuple count
and mixed-radix indices are far below `size_t` overflow. The source accepts
exploratory parameters, so the reproducibility instructions must prescribe
the exact theorem parameters rather than promise these bounds for every
possible command-line input.

## Verdict

The optimized and original acceptance conditions are exactly equivalent.
The shortcuts are sound for every branch, including zero slack, negative
coefficients, empty row polygons, missing matching edges, and degenerate
row polygons. No arithmetic or cache-lifetime defect was identified.
