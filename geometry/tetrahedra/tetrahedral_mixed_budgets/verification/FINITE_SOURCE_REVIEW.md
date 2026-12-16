# Review of the unchanged finite verifier at the new parameters

## Scope and source

This review concerns the C++ file with SHA256
`5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c`,
run with the exact tuple
`821 500 16940 8192 16940` after its first/end root indices.
The implementation is unchanged from the enriched finite source supplied
inside the cubic-amplification attachment. The new assertion requires a
fresh complete run at these parameters; earlier logs are not used to infer
success. The scalar/native-arithmetic audit has passed. Full execution
coverage is asserted only after the new run manifest and every log pass the
separate `audit_records.py` check.

The proof is computer-assisted mathematics. This review and source/range
checks are not a second complete implementation of the finite forest and
are not proof-assistant formalization.

## Domain and subdivision

`contract` intersects each depth box with nonnegativity, descending order,
and the exact sum `DQ=16940*(2^20/8192)`. Every interval tightening is an
outward logical consequence of these conditions. Five passes need not
reach a fixed point: stopping early can only leave a larger enclosing box.
For `GN=DN`, its nonlinear exclusion reduces exactly to
`(1+a_i)^2 <= 3 theta_0`. Exclusion uses a lower bound on the relevant
nonnegative depth, so every discarded box is empty in the stated domain.

The three complementary pairings receive independent digits in base five.
The function `cap` implements `(01,23)`, `(02,13)`, `(03,12)` with the
orientations stated in the paper. Running roots `0,...,124` covers all
five-cubed rectangle assignments.

A depth split uses two closed subintervals sharing their midpoint.
The three-way minimum-index branch covers every possible minimum of
`N_ij=Y_ij-a_j` in a row. Ties are safely repeated. The four minimum-value
bins cover `(-infinity,1/8]`, `[1/8,1/4]`, `[1/4,3/8]`, and
`[3/8,infinity)`. Finite coordinate bounds keep all row polygons bounded.
The absence of progress or exhaustion of a depth/node cap returns failure;
it never accepts an unresolved cell.

## Outward row polygons

For a depth box, `rows` enlarges each actual coordinate interval by using
lower depth endpoints in lower bounds and upper endpoints in upper bounds.
For example its main upper bound is

    Y_ij <= a_j + min(1,theta_0/(1+a_i))
         <= upper(a_j) + min(1,theta_0/(1+lower(a_i))).

At `GN=DN`, the two epsilon corrections vanish. Rational division is rounded
outward with the signed `fl`/`ce` functions. Minimum-coordinate inequalities
use `upper(a_min)-lower(a_k)` on their right sides, again enlarging the
allowed set. The row sum is retained exactly at `1+D_0`.

The coordinate normal vectors and minimum-coordinate normal differences
have all possible row-sum intersection determinants in
`{0,+/-1,+/-2,+/-3}`. Every nonzero determinant divides six. Cramer's rule
therefore represents each row-polygon vertex exactly with denominator
`S=6Q`, `Q=2^20`. All candidate intersections are checked against every
inequality before inclusion; duplicates are removed. A nonempty bounded
polygon, segment, or point has at least one vertex, so an empty list
validly excludes the row domain, including degenerate cases.

## Acceptance implications

The theorem's two alternatives are a corner determinant at least
`tau_0=Rhat_0^3/27`, or total positive pair defects at least `C_0`.
Every acceptance test proves that both alternatives cannot fail.

- `pure_defect` uses only mutually minimizing pairs. It bounds each
  product of selected `N` coordinates above by the largest of its four
  interval endpoint products. It bounds each `a_i a_j` below by the product
  of nonnegative lower depth endpoints. The sum of these raw selected
  defects never exceeds the sum of all positive defects.
- `pure_defect_rows` uses exact endpoint ranges from the row polygons.
  The selected pairs form a matching, so the defect objective is affine in
  each participating row coordinate separately. Its minimum is therefore
  attained at one of the sixteen endpoint choices. For each choice the
  remaining depth dependence is affine and is minimized on the fixed-sum
  depth box by sorted slack allocation.
- `pure_corners` picks one corner and checks every product of the three
  relevant row-vertex sets. The corner polynomial is separately affine in
  each of those rows. Hence the all-vertex comparison proves the bound
  over their entire product, an outward enlargement of the true domain.
- The final mixed test uses a fixed nonzero nonnegative tuple of corner
  weights and defect multiplier. For fixed rows its objective is affine in
  the depths, and for fixed depths it is separately affine in each full
  contact row. The code tries one candidate at a time and requires it to
  pass every tuple of row vertices. It does not exchange the existential
  candidate and universal row-tuple quantifiers. Lazy tuple caching only
  avoids recomputing previously visited exact data.

The mixed objective is

    sum_m k_m (D_0-a_m) (27 T_m-Rhat_0^3)
      +27 mu (sum_selected Delta_ij-C_0).

Every `D_0-a_m` is positive: the nonlinear depth cap gives
`a_m<=sqrt(3theta_0)-1<D_0`. If all corner residuals and the positive-defect
residual were negative, this objective would be negative for every
nonzero nonnegative candidate. Thus a nonnegative lower bound excludes a
counterexample. The implemented weights satisfy `0<=k_m<=3` and
`0<=mu<=64`; the late appended candidates change only the searched family,
not this acceptance implication.

Sorted slack allocation is exact. For upper-endpoint coordinates write
`a_i=upper_i-s_i`, with `0<=s_i<=upper_i-lower_i` and a fixed sum of slack.
An affine objective is minimized by assigning slack in ascending order
of its coefficients, with each coordinate capped at its capacity. The
code's fast preliminary bound using the cheapest coefficient is a valid
lower bound even when it assigns more slack than that coordinate can
receive; if the bound is inconclusive, the exact capped allocation is
performed.

## Constant support budget at GN=DN

The generic `budget` function evaluates two endpoint formulas and a
uniform expression. At the present specialization `GN=DN`, the first
endpoint equals the uniform budget `ceil(Q*R_0)`, so its expression
`min(uniform,max(first,second))` returns exactly this uniform budget.
Thus the finite theorem has a constant corner threshold; it imports no
geometric lower bound for the uncontracted depth.

The redundant second endpoint is still evaluated in the implementation
and is therefore included in the native-arithmetic audit.

## Integer safety

The primary comparisons are exact signed-128 integer arithmetic. A
separate auditor reconstructs all fixed parameters, cap rectangles,
rounding, Cramer determinants, and termwise bounds without invoking a
finite traversal. At these parameters:

- `2<=D_0<2.1`, `1+D_0<3.1`, `Rhat_0<4`, and `0<C_0<1`.
- The main-stage absolute bound is
  `189936*10^6*Q*S^3 < 2^126 < 2^127`.
- The projected-row defect stage is below `2^92`; the direct interval
  defect stage is below `2^65`.
- Cramer/membership geometry, including rejected candidate coordinates,
  is below `336Q<2^29` in signed-64 arithmetic.
- All products evaluated before explicit promotion to signed-128 are
  separately bounded within signed-64 range.
- Auxiliary support-budget numerators and directed-division corrections
  are below their verified signed-128 bounds.

These are bounds on sums of absolute terms before cancellation, so they
also control intermediate partial sums. Floating-point conversion is used
only in elapsed-time and unresolved-box diagnostics, never to accept a
leaf.

## Evidence required for a completed proof

The completed run must have all 125 disjoint root ranges, zero exit codes,
matching source and log hashes, correct exact parameter/cap headers, and
one terminal `PASS` in every log. For every tree and the aggregate forest,
check

    nodes = accepted + empty + binary + ternary + quaternary,
    nodes = roots + 2 binary + 3 ternary + 4 quaternary.

The generic record auditor enforces all these conditions and rejects
partial manifests, missing roots, changed logs, unexpected diagnostics,
failed assertions, node-cap exits, and unresolved leaves.


## Completed execution receipt

The fresh computation has now completed successfully on all 125 roots.
The complete record audit passed with 20,295,723 visited nodes, 13,600,634
accepted leaves, 3,498 empty nodes, 2,958,100 binary subdivisions, 554,566
ternary subdivisions, and 3,178,925 quaternary subdivisions.
The maximum depth is 35 and the unresolved-case count is zero.
The accepted leaves include 6,332,198 counted as defect leaves.

The final manifest SHA256 is
`e99130f20d4479e97f81e8351a7de10e6a9dedfe9d69cf3ae851539be244f2c1`.
The receipt is `full_1642_audit.json`; `finite_result.json` gives its compact
summary. The source hash is unchanged from the value stated above.
