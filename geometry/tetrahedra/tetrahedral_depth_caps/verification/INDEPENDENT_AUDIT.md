# Independent finite-domain and mean-retention audit

## Scope

This note concerns the fixed inherited finite contact alternative at
`theta0 = 327/200`, `D0 = 8461/4096`, and the new retained-mean variance
estimate in `research/root/check_sharp_variance.py`. It is a mathematical
and implementation review, supported by exact record audits and selected
fresh executions. It is not a proof-assistant formalization or a fresh
125-case traversal.

The primary finite source has SHA-256
`2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b`.
All inspected original source/report bytes agree with the uploaded archive.

## 1. The exact finite statement

Let `a0 >= a1 >= a2 >= a3 >= 0` have sum `D0`. For each of the three
complementary edge matchings, choose one of the five cap rectangles

```
(635000,509546), (509546,635000), (596200,557285),
(557285,596200), (557400,557400),
```

with denominator `10^6`. Define `Nij=Yij-a_j` off the diagonal, and suppose

```
Y_ii=0,
sum_(j != i) Y_ij = 1+D0,
(1+a_i)^2 <= 3 theta0,
max(0,a_i+a_j-c_ij) <= Y_ij <= a_j+min(1,theta0/(1+a_i)).
```

The inherited complete forest establishes the alternative

```
max_m T_m >= tau0   or   sum_(i<j) (a_i a_j-N_ij N_ji)_+ >= C0,
```

where `T_m` is the sum of the two directed three-cycles on the complementary
three vertices, and

```
Rhat0 = 3705983/1048576,
tau0 = Rhat0^3/27
     = 50899119362977097087/31128880624384868352,
C0 = 468627/1000000.
```

These thresholds are outward roundings. In particular,
`tau0 > theta0` and `C0 > 35343/10000-1-D0`. They cannot be replaced by
an assumed computation at a larger input `theta`.

## 2. Continuous coverage and leaf acceptance

I reviewed the primary source, not only its logs. The following are the
main soundness checks.

* The case number's three base-five digits assign one rectangle independently
  to each complementary matching. Both orientations occur, and sorting the
  depths is therefore legitimate.
* The cap cover follows from endpoint excursion bounds and exact evaluations
  of the complementary-pair inequality at `t=1/2` and `t=643/1000`.
  These rational evaluations choose necessary inequalities; they do not
  sample the continuous contact domain.
* Depth contraction retains all nonnegative sorted depths on the exact sum
  plane. Five propagation passes need not reach a fixed point; stopping early
  leaves a larger domain.
* Depth bisections overlap on their common boundary. All three possible
  minimum-coordinate indices are retained, including ties. The four value
  bins have unbounded first and last bins. Every parent is covered.
* Row bounds are rounded outward and use depth endpoints only in directions
  enlarging the polygon. Minimum-index constraints are relaxed to
  `Y_im-Y_ik <= hi_m-lo_k`. The row polygons can include rows that are
  mutually incompatible with a single depth vector; this enlargement is
  harmless for a universal lower bound.
* Every bounded nonempty row polygon has a vertex even when it degenerates
  to a segment or a singleton. The sum plane together with two independent
  active constraint planes finds all vertices. The possible nonzero normal
  determinants are exactly `+/-1`, `+/-2`, `+/-3`; scale `6Q` represents
  all vertices exactly.
* A mutually minimizing edge set is a matching. Its signed defect sum is
  bounded above by the sum of all positive defects. The algebra
  `a_i a_j-N_ij N_ji = a_i Y_ij+a_j Y_ji-Y_ij Y_ji` makes each fixed
  signed sum affine in the depths and separately affine in whole rows.
* Pure-corner acceptance checks one fixed corner against every vertex tuple.
  Mixed acceptance fixes one candidate before testing every row tuple.
  The existential/universal quantifier order is correct. The lazy cache
  preserves the full lexicographic tuple enumeration.
* For a fixed tuple, the allocation of depth slack to the smallest
  coefficients first is the exact linear minimum over a box intersected
  with the sum plane. Its cheap unrestricted-allocation shortcut is a lower
  bound. Both acceptance paths are sound.
* The coefficients of every mixed residual are nonnegative, and
  `D0-a_i>0` on the admitted domain. Thus simultaneous strict failure of
  both finite alternatives would make each accepted residual negative.
* A node cap, depth limit, or unresolved cell returns failure, never success.

No unsound acceptance step was found at the fixed parameter tuple.

## 3. Arithmetic ranges

The source promotes the large products to signed 128-bit arithmetic before
they become large. A separate audit reconstructs the conservative envelopes
from the invariants `D0<2.1`, row sum `<3.1`, at most two matching edges,
weights `k_i<=3`, and defect multiplier `mu<=16`.

With `Q=2^20`, `S=6Q`, and `H=10^6`, absolute intermediate sums in the
principal mixed test are below

```
105000 H Q S^3
= 27418437588859789682336071680000000000
< 2^125 < 2^127.
```

The bound is a sum of absolute term bounds, so it does not assume
cancellation. The pure row-defect stage is below `67 H Q S^2 < 2^92`,
the direct two-edge defect comparison is below `18 H Q^2 < 2^65`, and
the Cramer-rule integer operations are below `336 Q < 2^29` in signed
64-bit arithmetic.

Although the general support endpoint formula is inactive after its
minimum is taken at `GN=DN`, it is still evaluated. Its largest numerator
plus denominator is below `2^115`; this also checks the directed-division
adjustment. Parameter initialization and cover construction were checked
with exact integers in the inherited audit.

These bounds are for the specified tuple. They do not certify arbitrary
command-line parameters of the exploratory C++ program.

## 4. Fresh and inherited verification

The new read-only script `code/check_finite_records.py` imports no module
from the inherited package. It checks the source hash, exact tuple, exact
header and cover, every log hash, all 125 distinct one-case ranges,
successful termination, absence of unresolved markers, all tree identities,
threshold rounding, cap margins, determinant scales, and arithmetic bounds.
It independently obtains these full-forest totals:

| Quantity | Total |
|---|---:|
| Nodes | 17,679,990 |
| Accepted leaves (including polygon emptiness) | 11,866,343 |
| Depth-empty leaves | 3,586 |
| Binary splits | 2,525,693 |
| Ternary splits | 508,993 |
| Quaternary splits | 2,775,375 |
| Defect leaves | 5,475,473 |
| Maximum depth | 36 |

Two completed fresh primary executions are:

| Execution | Nodes | Accepted leaves | Empty | Max depth |
|---|---:|---:|---:|---:|
| Native optimized, case 124 | 53,266 | 34,487 | 24 | 28 |
| Undefined-behavior sanitizer, case 109 | 47,273 | 30,464 | 25 | 28 |

Both reproduce every inherited integer counter, with exit code zero.
Selected replay is a reproducibility check; the complete inherited
forest remains the premise for universal finite coverage. An optional
independent GMP case 124 was started, then canceled (exit 130) because its
known runtime was roughly 24 minutes. It is not counted as completed
verification; its partial log proves nothing. Completed inherited GMP
records remain available, without a claim to a fresh GMP execution.

## 5. The retained-mean variance lemma

Put `beta=5/2`, `E=7/100`, `1<=m<=1+E/3`, and `0<=H<=1/2`. Write

```
A=1+beta*m,
C=A^3*m-beta^2*A,
D=A^3-beta^3,
C0=(1+beta)(1+2beta),
D0=(1+beta)^3-beta^3.
```

For a centered tilted row, its transformed-product constraint and
`J <= H W/6` give

```
W/g <= V(m,H)
     = 2 A^3 (m^2+m+1) / [3(C-DH/3)].
```

The denominator at `m=1` is at least `395/24>0`. Its derivative with
respect to `m` is

```
3 beta A^2 (m-H/3) + A^3-beta^3 > 0,
```

so all cross multiplications preserve direction. The desired comparison
`V(m,H)<=V(1,H)` is precisely

```
J_cross(m,H)
=3(1+beta)^3(C-DH/3)
 - A^3(m^2+m+1)(C0-D0H/3) >= 0.
```

This polynomial is affine in `H`, has degree at most five in `t=m-1`,
and vanishes at `t=0`. Its quotient by `t` has degree at most four.
The primary code's positivity check at `H=0` and `H=1/2` therefore proves
all intervening `H`.

I independently reconstructed both degree-four Bernstein coefficient
vectors by evaluating the quotient at five rational nodes and solving the
Bernstein interpolation system with rational Gaussian elimination. No
primary polynomial-arithmetic function was imported. Every coefficient
matches the primary result and is strictly positive; the smaller endpoint
minimum is `857549/128`. The output is
`verification/sharp_variance_independent.json`.

The resulting uniform bound is

```
W <= [2(1+beta)^3 / (C0-D0H/3)] g.
```

The iterative local use is also justified: a centered triple has
`max_j h_j^2 <= 2W/3`, and the global coordinate bound implies
`h_j <= u-1 = 496491/1000000 < 1/2`. The algorithm takes outward rational
square-root and coefficient ceilings, then the minimum with the previously
valid coefficient. It never assumes that an iteration has reached a fixed
point. At `g=0` the global variance inequality already gives `W=0`.

## 6. A small guaranteed scalar improvement

With all strongest-input analytic constants unchanged, the final paired
excursion condition allows equality. Its exact limiting target is

```
theta_exact = 2/3+(theta0-2/3)*Gamma/D0
            = 16223117314/9915234375
            = 1.6361809212402...,
Gamma = 2068193/1000000.
```

The actual contraction satisfies `lambda<kappa`, so equality in the
rational budget still yields a strict contradiction. Also

```
2A-theta_exact = 342277/317287500000 > 0.
```

The resulting upper endpoint is
`(7228205859375/16223117314)^(1/3) = 7.637749340171428...`, improving
on `7.637750773632377...`. This is merely removal of a final rational
rounding loss, not the stronger new mean-retention/depth-dichotomy argument
being developed by the other tasks.


## 7. Independent audit of the new multiplicative amplification

Let `t_ij=p_ij-d` satisfy `0<t_ij<=h`, let
`delta_i=d-diag_i` belong to `[0,d]`, and assume
`prod_(j != i)t_ij >= A-b delta_i` with `A-bd>0`.
Then

```
G_ij=t_ij+delta_j >= t_ij(1+delta_j/h),
prod_(i != j) G_ij >= prod_j F_h(delta_j),
F_h(t)=(A-bt)(1+t/h)^3.
```

The column multiplicity is exactly three, so no factor is missing.
The function `log F_h` is strictly concave. Its derivative has the sign
of `3A-bh-4bt`, hence `3A>b(h+4d)` makes `F_h` increasing throughout
`[0,d]`. For a fixed total `S<=d`, log-concavity makes the product
minimal at a concentrated deficit vector `(S,0,0,0)`, giving

```
prod G >= A^3(A-bS)(1+S/h)^3.
```

For `S>=z`, scale each deficit by `z/S` and use monotonicity before
applying the concentrated-vector bound at `S=z`. For `S<=z`, the row
excess satisfies `g_i<=q+delta_i<=q+z`, so a local bound `t_ij<=h_z`
applies. If `h_z<=h`, global monotonicity also implies local monotonicity;
otherwise it suffices to check `3A>b(h_z+4z)` directly. If
`0<zeta<=S` and `zeta<=z<d`, the result is

```
prod G >= min { A^3(A-bz)(1+z/h)^3,
                A^3(A-b zeta)(1+zeta/h_z)^3 }.
```

The eight directed three-cycle products use each gap twice. Their
product is `(prod G)^2`, so AM-GM gives some corner determinant at least
`2(prod G)^(1/4)`. This proves the displayed fourth-power acceptance
criterion with no separate or incompatible row minimizations.

The new maximum-depth dichotomy is also sound. An actual depth contact
of row `i` satisfies

```
x_j <= alpha_j+min(1,theta/(1+alpha_i)).
```

If `a=max alpha_i<=a_star`, all contact rows have cap `1+a_star`.
If `a>=a_star`, choose a maximum-depth row. Since `D<=2+e` and the
function `2+e-a+theta/(1+a)` decreases in `a`, that row has cap
`2+e-a_star+theta/(1+a_star)`. Independently valid diagonal bounds
`d_low` and `d_special` in the two branches give
`S>=min(4(d-d_low),d-d_special)`. The dual cap hypotheses must hold
for each cap separately. Equality at the dichotomy cut causes no gap.

## 8. Completed independent check of the final new bound

The final parameter set was independently checked after its last update:

```
theta = 216324158/132203125,
e = 1369/20000,
d = 626243/10000000,
d_low = 124129/2000000,
d_special = 15097/250000,
A = 81753/100000,
b = 53/50,
z = 1/250,
zeta = 22363/10000000.
```

The new independent script `code/check_new_bound_independent.py` imports
no primary proof module. It reads the delivered diagonal and envelope
certificate JSON files, then independently checks:

1. The global coordinate barriers and starting variance bound.
2. Both endpoint retained-mean variance polynomials by exact Bernstein
   interpolation, including denominator positivity.
3. Every step of the three six-step diagonal variance bootstraps, with the
   stated outward rational rounding at scale `10^12`.
4. Each degree-four product-loss derivative polynomial by a separate
   rational power-basis interpolation. All coefficients are positive.
5. Every exact dual identity and inequality, including the rational
   square-root lower bounds and the strictly positive diagonal margins.
6. The general and depth-dependent actual-contact caps at the final
   target `theta`, and the exact forced total deficit.
7. Every envelope bootstrap at scale `10^10`, including the global
   coordinate fallback when the square-root bound exceeds `1/2`.
8. All 57 contiguous envelope cells and all 342 degree-five Bernstein
   coefficients, recovered by direct six-node rational interpolation.
9. The global and local amplification monotonicity conditions and both
   strictly positive fourth-power contradiction margins.
10. The four reflected-hull transfer conditions, with equality allowed in
    the paired cap because the actual contraction is strictly smaller
    than its rational upper bound.

The exact smallest envelope coefficient is

```
23796560188760576223445938346435810689840946809
/8589934592000000000000000000000000000000000000000000
```

and is greater than `0.00000277028`. The amplification margins are
approximately `0.0008724128` and `0.0006836823`, respectively. These
numbers are explanatory only; the checker compares exact fractions.

The independent local shifted-coordinate upper bound is

```
h_z = 16658415239/15000000000.
```

The independent transfer choices are

```
R = 88379/25000,
G = 26459/12500,
kappa = 5288125/5295232.
```

The paired-transfer margin is exactly zero; all other displayed transfer
margins are strictly positive. The resulting endpoint cube is exactly

```
729/theta = 96376078125/216324158,
```

whose cube root is `7.637561889170921352609980400976323...`.
It is smaller than the strongest attached endpoint by
`0.000188884461456370322630928663300...`.

The complete independent output is
`verification/new_bound_independent.json`, including hashes of the two
JSON inputs and all recovered coefficients. This verifies the numerical
premises of the new proof; the geometric arguments and inherited complete
finite alternative remain the separately identified mathematical premises.
