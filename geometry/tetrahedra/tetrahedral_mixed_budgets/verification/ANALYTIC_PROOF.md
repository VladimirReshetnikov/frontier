# New analytic certificate: piecewise affine pair bounds

## Statement and exact parameters

Assume the minimum-enclosure normalization and the corner inequality reconstructed
in the supplied cubic-amplification report. Write the barycentric support depths
of the original convex body as `alpha_i`, let `D=sum alpha_i`, `L=1+D`, and set
`r=|K|/|P|`. At

- `theta = 82121/50000 = 1.64242`,
- `e = 429/6250 = 0.06864`,
- `Gamma = 2+e = 12929/6250 = 2.06864`,
- `beta = 51/20 = 2.55`,
- `E = 7/100`, `ell = 5/8`, `upper = 8/5`,

an exact analytic certificate proves

`r^3 < 27 theta  ==>  D > Gamma`.

The depth threshold is numerically smaller than the supplied report's 2.0689,
but it is authorized at a substantially larger target theta. It must not be
presented as an improvement of depth at a fixed target. The combined upper bound
improves because the new finite theorem and refined transfer admit the larger
target. For context, the same piecewise mechanism separately passed exact checks
at `e=.06892`, `beta=2.55` and the old finite theorem's saturated target; those
exploratory parameters are not needed for the final proof.

The 63 closed intervals for `a=max alpha_i` are inherited unchanged from the
cubic-amplification report. Their 64 nodes, in increasing order, are the distinct
members of

`{n/40:20<=n<=38} union {n/200:190<=n<=220}
 union {n/400:396<=n<=420} union {23/20,6/5,49/40}`.

All other rational profile parameters and tangent points are freshly computed.
The lower actual-contact cap is still truncated at `1/2` exactly as in the input.

## What is inherited

For each profile, the geometric actual-contact weights and rational diagonal
certificates give `d_i<=d`, with `d_0<=d0` for the row indexed by a greatest
original depth. Set `delta_i=d-d_i`. Then

`delta_0 in [d-d0,d]`, `delta_1,delta_2,delta_3 in [0,d]`.

The tilted off-diagonal coordinates `p_ij` satisfy the transformed-product
inequality and `ell<p_ij<upper`. The sharp centered-variance certificate supplies

`prod_{j!=i}(p_ij-d) >= A-b delta_i`, with `A-bd>0`.

The complete cubic row expansion from the input is retained. The new step is
to use two affine two-coordinate bounds on different portions of the deficit
interval. A single line with slope six unnecessarily lowers its intercept
because it must remain valid well away from zero. The second line has slope
nine and a larger intercept, improving the pair bounds near zero deficits.

## Restricted two-coordinate lemma

Fix a closed interval `I=[l,u] subset [0,d]` and an affine function
`c(t)=C-kt`. Assume on I that `c>0` and `R(t)=A-bt>0`. Put

`s(t)=3+e-d+t`, `N(t)=d c(t)+R(t)`, `Y(t)=s(t)c(t)-N(t)`.

If throughout I

1. `3N-sc >= 0`,
2. `Y > 0`,
3. `(c+beta N)(2c+beta Y)^2 - (1+beta s/3)^3 N Y^2 >= 0`,

then any tilted row with diagonal deficit `t in I` satisfies

`(p_ij-d)(p_il-d) >= c(t)` for any distinct off-diagonal indices j,l.

Proof. The prospective coordinate barrier is `v=N/c=d+R/c`. The first two
conditions give `s/3<=v<s`. The last condition is exactly `R_s(v)<=1` for the
coordinate-ratio function in the supplied report, after multiplication by
positive denominators. Thus every off-diagonal coordinate is at most v.
Dividing the already established row-product bound R by the remaining positive
factor `p_im-d <= v-d=R/c` gives the claim. The proof is local in t; there is no
requirement to verify the line outside I.

## Two lines and the exact breakpoint

Each profile has two rational intercepts `C6<=C9` and lines

`c6(t)=C6-6t`, `c9(t)=C9-9t`.

The exact crossing is `tau=(C9-C6)/3`, with `0<=tau<d`. Set

`c(t)=max(c6(t),c9(t))`.

The high-intercept line is used on `[0,tau]`; the slope-six line is used on
`[tau,d]`. When tau=0 only the latter interval is needed. The restricted pair
lemma is certified independently on every nondegenerate active interval.
All cover endpoints and Bernstein coefficients are exact rationals.

Importantly, the proof does not assume the slope-nine line is valid over the
entire interval [0,d]. Its prospective coordinate barrier can exceed the row
sum for larger deficits, so checking only its active interval is necessary.

## Product lower bounds and the finite grid

For the other three indices j,l,m, define

`U_i = A-b delta_i + c(delta_i)(delta_j+delta_l+delta_m)
       +(ell-d)(delta_j delta_l+delta_j delta_m+delta_l delta_m)
       +delta_j delta_l delta_m`.

Expanding each directed-gap row as in the supplied report gives

`prod_{j!=i}(p_ij-d_j) >= U_i > 0`.

Subdivide each deficit coordinate at tau when tau lies strictly between its
lower endpoint and d. On every resulting rectangular box, the selected c for
each row is affine in that row's deficit. Hence each U_i is affine in each
coordinate separately. The sum `sum_i log U_i` is therefore separately concave
on each box. Its minimum occurs at a box vertex by successive endpoint
minimization. Joint concavity is not needed.

All unique grid vertices are tested. The ordinary rows have endpoints
`{0,tau,d}` when tau>0. The distinguished row has `{d-d0,tau,d}` if tau lies
inside its interval, and just `{d-d0,d}` otherwise. At tau both pair lines agree,
so the boxes share the same value and there is no boundary ambiguity.

The exact inequality tested is `16 prod_i U_i > theta^4`.

This implies `prod_{i!=j}(p_ij-d_j) > theta^4/16`. All twelve gaps are positive.
Each directed gap occurs in two of the eight directed triangular cycles. Thus
AM--GM gives that the sum of the eight cycle products exceeds `4 theta`.
They are paired into four admissible corner determinants, so one determinant
exceeds theta. The corner inequality yields `r^3>27theta`, contradicting the
counterexample hypothesis. This proves the stated depth authorization.

## Polynomial certificates

The affine row-product certificate is exactly the sharp variance construction
from the input, with new parameters. Its obstruction has degree at most 21
before cancellations; the primary coefficient representation has degree 19.
Every pair obstruction has degree at most eight. Positive row and pair factors,
positive Y, the coordinate barriers, the variance monotonicity condition, and
all diagonal dual assumptions are explicitly checked.

`code/verify_piecewise.py` reconstructs all rational geometric weights, dual
multipliers, polynomial coefficients, active pair intervals, and grid vertices.
It writes complete certificates. Candidate selection and floating-point
optimization are absent from this checker.

`code/audit_piecewise.py` imports no primary verification module. It independently
reconstructs geometry, solves the dual multiplier equations by elimination,
and reconstructs the polynomial Bernstein coefficients by direct rational
formula evaluation and finite-difference interpolation. It checks all interval
covers, active-line identities, and all grid vertices. Degree elevation accounts
for any difference between primary and independent coefficient totals.

The numerical optimizer is only a candidate generator. It is not a proof
premise and need not be included in the final package or installed by a reader.
Only Python's standard library is needed for the final primary and independent
analytic checkers. Assertions must stay enabled for the primary checker;
the independent checker uses explicit exceptions and remains active under `-O`.

## Completed verification results

Both the deterministic primary run and the independent reconstruction completed
successfully for the frozen final parameters.

| Component | Count |
|---|---:|
| Closed supporting-depth profiles | 63 |
| Rational diagonal dual certificates | 126 |
| Row-envelope Bernstein intervals | 393 |
| Restricted pair Bernstein intervals | 410 |
| Total continuous-domain intervals | 803 |
| Recorded Bernstein coefficients | 25,868 |
| Independently reconstructed coefficients | 26,654 |
| Deficit boxes after subdivision | 516 |
| Unique grid vertices | 3,385 |

The coefficient-count difference 786 is twice the number of envelope intervals:
the independent checker reconstructs the variance obstruction in the proved
maximum degree 21, whereas the primary algebra cancels its two highest terms.
Every coefficient representation is matched through exact polynomial identities.

The minimum dual margin is
`7.15769401669607422688018122509815646... * 10^(-7)` and in particular exceeds
`7/10^7`. The minimum grid margin is exactly

`46327074244468353599433209841247711 /
 76293945312500000000000000000000000000`

`=0.0006072182275370956042984909680312019976192`, which exceeds `6/10000`.

The latter occurs in profile 43, `[413/400,207/200]`, with

- `d=1231159/20000000=.06155795`,
- `d0=5355491/100000000=.05355491`,
- `A=204717/250000=.818868`,
- `b=107359/100000=1.07359`,
- `C6=74857/100000=.74857`,
- `C9=151/200=.755`,
- `tau=643/300000=.002143333333...`.

The weakest vertex is `(50019/6250000,0,0,0)=(.00800304,0,0,0)`.
At that vertex the four row lower bounds are

`506422510179/625000000000`,
`1031137869/1250000000`, `1031137869/1250000000`,
`1031137869/1250000000`.

The final parameter file has SHA-256
`8fda72237dd520401120b8a5e6c8cdc89f5be01cd9040cd003ce807ce732e2e6`.
An additional independent mathematical review of the restricted pair lemma,
positive row expansion, and piecewise separate-concavity argument found no gap.
That review is distinct from the independent computational reconstruction.

## Reproduction commands

From the research_analytic directory (or after renaming the files in a package):

```sh
python3 code/verify_piecewise.py \
  --params piecewise_164242_parameters.json --output replay_primary
python3 code/audit_piecewise.py \
  --params piecewise_164242_parameters.json \
  --certificates replay_primary --output replay_independent.json
```

The first checker writes exact certificate records to the specified output
directory. The second reconstructs them without importing the primary checker.
They require only Python 3 and its standard library. The six files in `code/`
are the complete analytic verification dependencies: the two new programs plus
four explicitly inherited helper modules. The SciPy candidate generator and the
unused exploratory certificate are not needed for reproduction.
