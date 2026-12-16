# Exact chamber certificate audit

## Files and scope

- `code/verify_162.cpp` is the frozen main verifier. Its only optional arguments are the first and one-past-last cap-case indices, between 0 and 125.
- `code/verify_chambers_parameterized.cpp` reproduces the originally recorded parameterized runs. Main-threshold calls pass `81 50 16939 8192` after the case range.
- `source_equivalence.json` records byte identity of the entire proof engine and cap generator in the parameterized and specialized sources. Only constants, assertions, parameter parsing, and comments changed.
- The paper gives the complete mathematical reduction from normalized contact and pair-defect inequalities to the finite check.

## Mathematical checks

The retained pair defect is

`d_ij = a_i Y_ij + a_j Y_ji - Y_ij Y_ji`.

For any fixed edge subset J, its sum is bounded above by the sum of all positive defects, hence by `r - 1 - D`. The subset chosen in the program consists of mutual minimum coordinates and is fixed on the whole row chamber. No positivity is assumed for an individual raw defect.

The tested polynomial is

`Phi = sum k_i (D-a_i) (T_i-theta) + mu (E_J-(R-1-D))`.

Its coefficient vector and multiplier are fixed while all row-vertex tuples are tested. It is separately affine in each contact row. The signed defect coefficients therefore cause no difficulty, unlike a coordinatewise-monotone lower-row argument. Outer row polygons preserve the row sum exactly and use safe outward bounds on the depths and minimum-coordinate constraints.

The program tests the exactly scaled expression `R_den * theta_den * Q * S^3 * Phi`, where `S=6Q`. Its affine minimization over depths retains their sum and box intervals, but may discard the sorted order. Discarding that restriction weakens the certificate and is sound. A greedy allocation in increasing coefficient order computes this relaxed affine minimum exactly.

Cramer's rule enumerates vertices using two active inequalities together with the sum equation. All nonzero determinant denominators divide 6. All candidate vertices are checked against every row inequality. The resulting integer coordinates are scaled by `6Q`. Duplicate removal uses exact equality. An empty vertex set implies the corresponding bounded polygon is empty, including degenerate segments or points.

The case cover is generated entirely using rational arithmetic and upward rounding. No real support-function or contact configuration is tested only on a mesh. Both depth bisections and the three choices of a smallest coordinate cover the complete real parent domain.

## Integer sizes

Here Q=2^22, S=6Q, 2<D<3, theta=81/50, R_den=1000, k_i<=3 and mu<=16.

Each retained row coordinate is nonnegative and at most `(1+D)S < 24Q`. This bound holds even for outer polygons. Each cubic cycle score is at most `2*(24Q)^3 = 27648 Q^3`. The centered score `50*C - 81*S^3` consequently has absolute value less than `2^21 Q^3`.

The coefficients of the affine depth objective have magnitude less than `2^34 Q^3`: the corner part is bounded by `1000*3*2^21 Q^3 < 2^33 Q^3`, and the defect part by `16*50*1000*(24Q)*(6Q)^2 < 2^30 Q^3` because the mutually minimizing pairs are disjoint, so each row enters at most one retained edge. Their sum is below `2^34 Q^3`.

The lower corner weights `DQ-H_i` lie between 0 and 3Q. There are four of them, and the total greedy allocation is at most12Q. To bound the complete scaled objective, retain the explicit constants: the centered score bound is `1,399,896 Q^3`; its corner coefficient is at most `4,199,688,000 Q^3`, and its defect coefficient at most `691,200,000 Q^3`. Thus each total affine coefficient is below `4,890,888,000 Q^3`.

For the full objective, four corner constant terms have total absolute value at most `12 * 4,199,688,000 Q^4 = 50,396,256,000 Q^4`. The defect constant has the following conservative components before multiplication by mu*50: the linear depth term is at most `1000 * (4*3Q*24Q) * 36Q^2 = 10,368,000 Q^4`; the reciprocal term is at most `1000*Q*(6Q)*2*(24Q)^2 = 6,912,000 Q^4`; and the positive defect-budget term is less than `1000*Q*(6Q)^3 = 216,000 Q^4`. Their sum times 800 is below `13,996,800,000 Q^4`. Finally all greedy allocations together contribute at most `12 * 4,890,888,000 Q^4 = 58,690,656,000 Q^4` in absolute value.

Thus every full acceptance value has absolute value less than `123,083,712,000 Q^4 < 2^37 * 2^88 = 2^125`, safely below the signed 128-bit limit 2^127. Products in the rational cap search are smaller. Row-vertex Cramer numerators and integer endpoint sums fit signed64-bit arithmetic. No floating-point number controls proof acceptance; floating output appears only in elapsed-time reporting and failure diagnostics.

This coarse bound intentionally ignores several sharper constraints. It covers outer-row envelopes as well as feasible contacts, which is essential for auditing intermediate arithmetic.

## Independent inspection

An independent review checked the formula scaling, row-minimum envelope, exact depth minimization, pair-defect signs, candidate persistence, and cap generator. No logical gap was found. A separately implemented verifier completed all 125 main-threshold cases and provides independent arithmetic verification; this source audit is not a proof-assistant formalization.
