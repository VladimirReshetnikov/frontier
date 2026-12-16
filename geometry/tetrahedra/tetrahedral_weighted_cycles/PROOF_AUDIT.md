# Independent audit of the weighted-cycle proof

## Result

The geometric reduction and exact algebraic certificate establish

\[
  \frac92\le v_*\le 9\sqrt[3]{\frac23}
  =7.8622241826266898\ldots.
\]

No mathematical defect was found in the proof or the standalone checker. The
claim remains a computer-assisted theorem, not a proof-assistant formalization.

## Geometric reductions

The mixed-area corner inequality and the single-pair rank-one deformation were
audited against the supplied reports. The latter uses genuine facet area
vectors with nonnegative weights; signed entries in its coefficient matrix do
not imply a signed area measure.

The auxiliary body `B=lambda*K+(1-lambda)*P`, with
`lambda=2/sum(a_i(K))`, is contained in the original body and contains P. Its
four depths sum to exactly two. The proof retains the original body's minimum
enclosure and volume throughout; it does not assert that the same tetrahedron
is a minimum enclosure for B.

Under the contrary assumption `r^3/27<3/2`, the pair deformation gives
`N_ij>=a_i-1/2`, and the one-contact corner gives
`N_ij<=min(1,3/(2*(1+a_i)))` and `(1+a_i)^2<=9/2`. The rational depth cap
`561/500` lies strictly above `sqrt(9/2)-1`. On this depth interval, the linear
upper envelope `7/6-a_i/3` is valid. These deductions were checked algebraically.

## Algebraic reduction

For fixed depths, the off-diagonal row polygon has the six vertex permutations
of `(a_i-1/2,(1+a_i)/3,7/6-a_i/3)`. Each directed cycle uses one entry from each
participating row. Thus the weighted sum is affine in each row separately,
justifying reduction to `6^4=1296` vertex patterns. Simultaneous index relabeling
preserves both the depth domain and the expression, so all 60 complete S4
orbits suffice. The checker verifies their complete memberships.

The depth polytope has the twelve permutations of `(h,2-h,0,0)` as vertices,
where `h=561/500`. Its four triangular upper facets and four hexagonal lower
facets produce a fan of 28 tetrahedra. The explicit boundary triangulation,
convexity, and interior coning prove coverage; the exact volume check gives an
additional independent check. Midpoint edge subdivision preserves coverage.

No nonnegativity of the relaxed `Y_ij` is assumed in the algebraic certificate.
This is legitimate: it certifies the polynomial on a larger domain than the
actual contact configurations. The actual contact cycles are nonnegative by
their minimum-coordinate constraints.

## Primary execution

Independent execution of `code/verify_weighted_cycles.py` passed all checks:

| Item | Count |
|---|---:|
| Raw row patterns | 1296 |
| Complete symmetry orbits | 60 |
| Initial tetrahedra per pattern | 28 |
| Initial cells | 1680 |
| Exact subdivision nodes | 1974 |
| Edge bisections | 147 |
| Bernstein-positive leaves | 1827 |
| Maximum depth | 8 |
| Coefficients per node | 35 |

The code uses Python integers and exact rational arithmetic, with no floating
point acceptance condition or third-party package dependency. Every proof
obligation uses an explicit exception rather than an optimizable assertion.

## Independent coefficient reconstruction

`code/verify_weighted_cycles_independent.py` reconstructs all 69,090 tested
coefficients with a different exact algorithm. Instead of expanding all
assignments of affine factors to vertices, it evaluates the homogenized quartic
at the 70 integer points `beta>=0`, `sum(beta)<=4`, then applies mixed finite
differences. For a homogeneous polynomial of degree four, the fourth mixed
difference with multiplicities alpha annihilates every other monomial of that
degree, and division by `product(alpha_i!)` gives its ordinary monomial
coefficient.

This independent algorithm uses scale `6q`, twice the primary checker's scale,
and verified that every coefficient is exactly 16 times the primary value. All
1974 cells and 69090 coefficient comparisons passed. The independently
reconstructed coefficients also reproduced the entire subdivision and leaf
counts. The script may be placed alongside `verify_weighted_cycles.py`, or may
be given its path as the first command-line argument.

## Final implication

The certified weighted sum is at least nine. The four weights `2-a_m` are
strictly positive and sum to six. If all four contact corners had determinant
score below `3/2`, their weighted sum would be below nine, a contradiction. The
corner inequality then yields `r^3>=27*(3/2)`, and therefore the stated upper
bound.
