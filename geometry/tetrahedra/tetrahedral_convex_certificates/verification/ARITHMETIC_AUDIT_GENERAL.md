# Generalized audit of the primary finite verifier

The checker `audit_finite_parameters.py` audits the primary source whose
canonical form has SHA-256
`2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b`.
The permitted changes are the list of nonnegative values in its primary
`mus` array, or the exact audited late-order block that copies original
zero-multiplier candidates and gives those copies additional nonnegative
multipliers. The checker normalizes those changes back to the original
bytes and verifies the above hash. It takes `TN TD DN DD` and
restricts its conclusion to `GN=DN`. Its scope is
parameter reconstruction, outward rounding, and native integer ranges. It
does not authorize a total depth geometrically and does not replace a
complete successful traversal.

## Fixed-source specialization

With `GN=DN`, both shifts in each row bound vanish. The depth admissibility
check becomes `(1+a_i)^2 <= 3 TN/TD`. The cap constraints are the five
rectangles computed by `cover()`. The uniform budget and the first endpoint
in `budget()` coincide, so the min/max expression returns the constant
`ceil(Q R)/Q`, with `Q=2^20` and `R=RN/10000`. The defect initializer becomes
`ceil(10^6 (R-1-D))/10^6`.

The revised scalar audit reconstructs these values with Python integers and
fractions, independently reconstructs all five cap rectangles, records the
rational supporting weight used for each cap, and enumerates every possible
row-normal determinant. The latter are `0,+/-1,+/-2,+/-3`, so the source's
common vertex scale `S=6Q` represents every vertex exactly.

## Continuous-domain soundness

The audited source contracts closed depth boxes by necessary sorted-order,
sum-plane, nonnegativity, and depth-cap inequalities. It enlarges each row
to a polygon using outward bounds on its depth interval. Bisection retains
the shared boundary; the three minimum-index children cover all ties; the
four value bins cover the full real line. A failed resource bound returns
failure.

The pure-corner stage fixes one corner and tests all its row vertices.
The mixed stage fixes one candidate and tests every four-row vertex tuple.
At a fixed tuple the polynomial is affine in the depths, and a greedy
allocation finds its exact minimum over the box intersected with the sum
plane. It is affine in each entire contact row separately, so validity at
all vertex tuples proves validity on the product of row polygons. These
quantifiers are essential; no per-vertex choice of certificate is inferred
to be uniform.

Defect candidates use a fixed matching of raw defects, bounded above by
the sum of all positive defects. This preserves affinity. Under the audit
range `D >= 2`, `theta < 1.65`, and `(1+a_i)^2 <= 3 theta`, each factor
`D-a_i` multiplying a nonzero corner weight is strictly positive. Therefore
an everywhere nonnegative candidate contradicts simultaneous strict failure
of both finite alternatives.

## Native integer ranges

The new audit enforces `2 <= D < 2.1`, `1 < theta < 1.65`, `0<C<1`, and
`Rhat<4`. The source itself gives nonnegative row entries of sum
`(1+D)S < 3.1S`, corner weights at most 3, defect multipliers at most `M`,
and at most two selected reciprocal pairs. These are the same invariant
bounds used in the supplied termwise arithmetic proof:

* main candidate partial sums: `B(M) * 10^6 * Q * S^3`, where
  `B(M)=42840+1269M+ceil((63/10)*(5100+ceil((837/10)M)))`;
* pure row-defect stage: `67 * 10^6 * Q * S^2 < 2^92`;
* direct interval-defect stage: `4*(2.1)^2*Q^2*10^6 < 2^65`;
* Cramer coordinates and membership expressions: `336Q < 2^29`.

The constant 42840 bounds all initial corner terms. The cached raw-defect
expression has absolute value less than `47*10^6*Q*S^3`, so its multiplier
contributes `1269M` in these units. Each affine coefficient has magnitude
at most `(5100+ceil(83.7M))*10^6*S^3`. The total correction uses slack less
than `6.3Q`, giving the last term in `B(M)`. For `M=64`, `B(M)=189936` and
the resulting envelope is

`49,597,603,446,454,028,696,230,324,862,976,000,000 < 2^126 < 2^127`.

These are absolute termwise bounds and do not assume cancellation. The
script recalculates the endpoint numerators and their division corrections,
the volume-ceiling search, cover construction, depth-cap comparisons, and
defect initializer at the selected parameters. It separately checks every
listed potentially large product evaluated before signed-128 promotion.
All quotient values narrowed to signed 64 bits are bounded.

The cap envelope is recomputed as three times the largest outward cap,
instead of retaining the old fixed value 1905000. The script supports only
the source family just described: any source change beyond these multiplier
extensions is rejected. The multiplier bound is inferred or supplied explicitly
with `--max-mu`, and all bounds are recalculated. Enlarging the parameter
range or changing the corner-weight family requires a new audit.

## Usage

```sh
python3 code/audit_finite_parameters.py 41 25 16928 8192 \
  --source code/verify_contacts.cpp --max-mu 64 \
  --output verification/arithmetic_audit.json
```

The JSON records the complete exact parameters, cap rectangles, rounded
thresholds, and integer bounds. Successful execution establishes the stated
arithmetic properties, independently of whether the finite search at those
parameters succeeds.
