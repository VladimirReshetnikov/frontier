# Independent audit of the new analytic ingredients

Auditor: certificate_and_search agent. This file records algebraic and domain
checks, not a second numerical optimizer.

## Weighted tilted diagonal lemma

Read `research/audit_tilt/weighted_tilt_diagonal.md` and
`check_weighted_tilt_diagonal.py` in full. The derivation is valid subject to
the stated scalar hypotheses and the geometric cap `U^2 >= 3 theta` (which
must be checked by the final combined certificate, since the standalone
diagonal checker takes `U` as an input).

For beta > 0, let

    F_beta(p) = log(p/(1+beta p)).

Its second derivative is negative. Jensen gives the transformed-product
upper bound by `m^3`, so the transformed product being at least one implies
`m >= 1`. For fixed sum `s` and one coordinate `p`, the exact envelope is

    E(s,p) = (1+beta*s/3)^3
             * p*((s-p)/2)^2
             / ((1+beta*p)*(1+beta*(s-p)/2)^2).

For fixed `p`, its logarithmic derivative in `s` is

    3 beta/(3+beta*s) + 4/((s-p)*(2+beta*(s-p))) > 0.

For fixed `s`, `log E` has derivative
`F_beta'(p)-F_beta'((s-p)/2)`, negative above `p=s/3` and
positive below it. Therefore one rational upper-coordinate endpoint test
at `s=3+q` certifies all smaller row sums in the contradiction range.

With centered entries `h_j=p_j-m`, set `W=sum h_j^2`, `J=product h_j`,
`A_m=(1+beta*m)^3`. The exact identity is

    A_m*(m^3-1)
      >= (A_m*m - beta^2*(1+beta*m))*W/2
         - (A_m-beta^3)*J.

The coefficient of `W` increases for `m>=1`. Its value at one is
`(1+beta)*(1+2beta)`. The coefficient of `J` is positive and increasing.
The bound `J <= H W/6` is valid whenever all centered entries are at most
`H`: if `J>0`, the entries are `A,-b,-c` with `A=b+c <= H`; then
`6 A b c <= H*(A^2+b^2+c^2)` follows from `4bc <= A^2`.
This proves exactly the stated `W <= Wc*g` bound and its positive-denominator
guard.

The actual depth-contact coordinates `w_j` are nonnegative, sum to `L`, and
are bounded by `U`. For `U<L<2U`, the maximum square sum on that capped
simplex is `U^2+(L-U)^2`, achieved at a permutation of `(U,L-U,0)`.
The centered variance `V(L)=U^2+(L-U)^2-L^2/3` has derivative
`4L/3-2U`, negative when `L<3U/2`. The checker enforces this for the
whole range through `3+e<3U/2`.

The tangent gives `sum w_j/p_j <= 3-beta*a`. The left side is positive,
so the right side is positive even before division. Weighted Cauchy then
gives the lower covariance

    L^2/(3-beta*a) - L*s/3
      = L*a*(1+beta*m)/(3-beta*a).

Under `a>d`, every positive factor permits the claimed lower bound at
`L=3+d`, `a=d`, `m=1`. Thus the scalar diagonal contradiction is sound.

## Variance retained in shifted product rows

Read `research/reflected_improvement/variance_retention.md` in full. Let
`D(m)=(1+beta*m)^3-beta^3`. Expanding the transformed-product constraint gives

    D(m)*P >= 1+3beta*m+3beta^2*m^2-beta^2*W/2.

Since `D(m)-(1+3beta*m+3beta^2*m^2)=beta^3*(m^3-1)`,
the asserted lower bound for `P` follows. Expanding `product(p_j-d)`
retains the favorable `+d W/2` term. The guard

    d <= beta^2/D(M)

is essential: it makes `beta^2/D(m)-d` nonnegative on the full range so
that replacing `W` by its upper bound has the correct inequality sign.
Using `D(m)>=D(1)` then gives the advertised coefficient
`C_G(d)=Craw_G-d*W_G/2`.

**Range correction communicated to both agents:** the draft note's claim
that `C>0` and `d<3` make `f_G` decreasing is too broad. Its derivative is

    f_G'(g) = -C -2d -(2d/3)g +d^2.

Use the actual safe range `0<d<1` (or `d<2`) in the formal lemma and checker.
All intended numerical parameters are near `d=0.06`, so this correction
does not affect the intended result. The second derivative `-2d/3` is
negative, which confirms the required concavity.

The two-range continuation uses concavity in the correct direction: a
function lies above the chord between its endpoint values. The proposed
line is below the local bound at `q` and `G`, and below the global bound
at `G` and `e`. The condition `C_loc<=C_glob` ensures the local bound is
at least the global one at `G`. For `g<=q`, local monotonicity gives the
constant bound `A`; for `g<=q+delta`, a positive line slope penalty gives
`A-b*delta`.

## Root's improved two-coordinate bound

Let the unshifted row product be at least `pmin>0`, the row sum at most
`S`, and the third coordinate `t` lie in `[ell,u]`. The other two shifted
coordinates have product at least

    pmin/t - d*(S-t) + d^2.

The derivative is `d-pmin/t^2`, strictly negative throughout the interval
if `d*u^2<pmin`. Thus the valid uniform lower bound is

    c = pmin/u - d*(S-u) + d^2.

This improves the previously used `S-ell` term. The final checker must
include `ell>d`, `pmin>0`, `d*u^2<pmin`, and `c>0`.

## Common-shift monotonicity and cycle extraction

With `delta_i=d-d_i`, each shifted gap is
`G_ij=(p_ij-d)+delta_j`. Positivity follows from `p_ij>ell>d`.
The row-product expansion has nonnegative quadratic and cubic terms in
the `delta_j`, so retaining its linear terms gives

    U_i=A-b*delta_i+c*sum_(j!=i)delta_j.

If `b>=0`, `c>0`, and `B=A-bd>0`, then
`B<=U_i<=A+3cd`. Its log-product partial derivative is bounded below by
`-b/B+3c/(A+3cd)`, positive when `3cB>b(A+3cd)`.
Consequently all twelve gap factors have product at least `A^4`.
Every directed edge appears twice among the eight directed triangular
cycles, so their product is at least `A^8`. AM-GM gives sum at least
`8A`, and one of the four two-cycle corner determinants is at least `2A`.

### Stronger cube-vertex replacement

The final candidate replaces the sufficient differential condition by a
weaker exact finite condition. This replacement is valid. On the positive
cube, `sum_i log U_i` is concave because each `U_i` is positive affine.
Every cube point is a convex combination of its vertices, so this concave
function is at least the minimum of its vertex values. At a vertex with
exactly `k` coordinates equal to `d`, the product is

    [A+((k-1)c-b)d]^k * [A+kcd]^(4-k).

The `k=0` value is `A^4`. Checking the four inequalities for `k=1,2,3,4`
therefore proves `product U_i>=A^4` on the whole cube. Symmetry justifies
using five vertex types instead of all 16 vertices. Positivity still
requires `b>=0,c>=0,B=A-bd>0`; the exact checker should enforce these.

## Clipped excursions and transfer boundaries

The existing shifted transfer is sound at clipping boundaries. For
`beta_ij=(lambda*b_ij-u)_+`, if both complementary values are positive,
the expansion remainder is

    t(1-t)*[-lambda*(1-lambda)*b*c-lambda*u*(b+c)+u^2] <= 0.

For `u>0`, positivity of both clips gives `lambda*(b+c)>2u`; for `u=0`
the remaining first term is nonpositive. If exactly one clip is positive,
the endpoint bound `b,c<=theta-1` gives the desired estimate. If both
vanish, the product is one. Thus the maximum with one handles every case.

The elementary cap-difference bound is maximized at `s=theta`, equal to
`(theta-theta0)/theta`; it is valid for all `s=1+a>=1`.
The interpolated point `lambda*p_i+(1-lambda)*v_j` has the same negative
`i`th coordinate as the selected contact and its `j`th coordinate exceeds
that contact's by exactly `2u`. The one-contact corner lemma only needs
this negative coordinate and membership in the original body, not a true
minimum contact of that original body.

For the defect transfer, `A<R-1` follows from `1+A<=r<R`, hence
`lambda=D0/A>D0/(R-1)`. Therefore the quadratic
`lambda^2*(R-1)+D0*(1-2lambda)` increases throughout the relevant
interval up to `kappa`, justifying substitution of `kappa` in the upper
bound. Strictness is preserved by `r<R` and `lambda<kappa`.

## Stronger endpoint diagonal specialization

Read the final `research/audit_tilt/weighted_tilt_diagonal.tex` in full.
Its endpoint refinement is valid. The necessary ratio is

    R(a,g) = (3+a+g)^2*a^2*(1+beta*(1+g/3))^2
             / ((3-beta*a)^2*V(3+a+g)*g).

For fixed positive `g`, the ratio increases in the diagonal `a`, because
the numerator factors increase and the positive variance factor decreases.
Replace `a>d` by `d`. The logarithmic derivative in `g` of `R(d,g)` is
bounded above by

    4/3 + 2U/V(3+e) - 1/g.

Indeed the two positive numerator log derivatives are each less than `2/3`;
and `-V'/V <= 2U/V(3+e)` throughout the range. The exact guard
`q*(4/3+2U/V(3+e))<1` makes the derivative negative on `(0,q]`.
Thus the ratio is minimized at `g=q`, precisely as required by the final
checker. If `g=0`, the variance bound forces `W=0` and the positive tangent
covariance gives an immediate contradiction. This endpoint proof does not
mix incompatible row-sum extremizers.

## Final exact specialization: passed

Read `research/reflected_improvement/check_analytic.py` in full and reran
it independently. All 53 rational comparisons passed. The selected constants
are

    theta=409/250, beta=9/4, e=13563/200000, d=197/3125,
    q=191/40000, local G=1/100, U=4431/2000,
    H_diagonal=459/4000, H_global=4733/10000, H_local=1687/10000,
    ell=6437/10000, u=14733/10000,
    D0=8461/4096, theta0=327/200, R0=35343/10000,
    R=353501/100000, Gref=211625/100000.

The output is `analytic_checked_independent_run.json`. Representative positive
margins are:

| Check | Approximate margin |
| --- | ---: |
| Weighted tilted diagonal | 0.0000441440583438670 |
| Depth authorization `2A-theta` | 0.0000266057097661484 |
| Cube vertex k=1 | 0.0133650245787840 |
| Cube vertex k=2 | 0.0292227602455178 |
| Cube vertex k=3 | 0.0474171515264927 |
| Cube vertex k=4 | 0.0678421130843394 |
| Effective pairs | 0.00000372096673703079 |
| Elementary row caps | 0.000129358666837539 |
| Corner transfer | 0.0255214498495633 |
| Defect transfer | 0.000259254199579440 |

The checker deliberately uses the weaker corner/defect thresholds
`theta0` and `R0-1-D0`, so the inherited upward-rounded acceptance thresholds
provide extra unused slack. Every proof comparison uses `Fraction`; floating
point and Decimal values are presentation-only.

A separate symbolic expansion checked the transformed centered identity,
raw product identity, and shifted product identity from their original
products. All three simplify exactly to zero; the result is recorded in
`symbolic_identities_checked.json`.

No outstanding mathematical defect was identified in the final selected
analytic argument. The substantive dependency that remains computer-assisted
is the explicitly inherited complete finite alternative. Fresh checks of
that dependency and selected primary/independent replays are recorded in the
companion finite-alternative appendix.
