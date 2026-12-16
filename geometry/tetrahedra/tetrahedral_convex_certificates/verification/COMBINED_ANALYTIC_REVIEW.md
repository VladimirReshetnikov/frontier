# Review of the final combined analytic certificate

**Target:** `theta = 82029/50000 = 1.64058`.

**Reviewed deliverables:** the final analytic files in `code/` and
`verification/`, including the diagonal proof, both diagonal
certificates, the sharp-envelope and affine-pair producer, the independent
interpolation checker, the sixteen-vertex records, the combined wrapper, the
final-transfer checker, and the three new manuscript section fragments.

**Conclusion:** No mathematical correction is required in the reviewed final
analytic construction. This review does not replace the separate complete
finite-contact traversal.

## Hypotheses and geometric interfaces

1. The actual original-depth contact and the tilted support point are kept
   distinct. The reciprocal tangent is evaluated at the actual contact; the
   transformed-product inequality is satisfied by the tilted point.
2. The actual sum `L` varies over `[3,3+e]`. Uniform reciprocal weights have
   derivative `(0,1,0)`. The distinguished weights, whose lower cap is
   `m(L)=(L+2)/3-theta`, have derivative `(0,2/3,1/3)`. Both derivatives are
   nonnegative and sum to one. Consequently the fixed endpoint weights are
   valid with the explicit relaxation `(3+e-L)/ell`, rather than imposing the
   endpoint lower cap on contacts of smaller sum.
3. The dual upper bound has positive derivative in `L` and negative derivative
   in the diagonal because `mu<ell`. The endpoint comparison therefore has
   the required direction. Convexity, tangent errors, and the rational bound
   `log(T)>=1-1/T` all have the correct signs.
4. The diagonal coordinate box `(1/2,2)` concerns sums at most `3+e`. The
   later variance box `(1/2,8/5)` is proved separately for sums at most
   `3+E`. These different upper endpoints are compatible.
5. The fixed distinguished bound is denoted `d_*` in the text and `d0` in the
   parameter file. The actual distinguished diagonal is `d_0`. The resulting
   deficit domain is `[d-d_*,d] x [0,d]^3`, with positive first lower endpoint.

## Sharp envelope and amplification

- The discriminant identity gives `54 J^2 <= W^3`; its substitution yields
  `aW-D W^(3/2)/(3 sqrt(6)) <= B`. The global range bound gives `W<1`.
  The checked comparison `24 a_min^2>D(E)^2` makes the latter expression
  strictly increasing throughout the required variance interval.
- The polynomial certificate checks `V>0`, `0<=U<=V`, `Z>=0`, and
  `54 V Z^2-D^2 U^3>=0`. In particular, the sign of `Z` is checked before
  removing the square. These conditions imply `W<=U/V` and the stated
  shifted-product bound.
- The affine-pair barrier is the denominator-cleared coordinate inequality
  at `v=d+R/c`. Its side conditions place `v` on the decreasing branch and
  below the total sum. Division by the remaining shifted coordinate is
  legitimate because the lower coordinate barrier is larger than `d`.
- Each row's directed-gap product is bounded below by its constant and
  linear deficit terms. The omitted terms are nonnegative. Each resulting
  `U_i` is positive and affine in each separate variable. Thus separate
  log-concavity reduces the four-variable minimum to exactly sixteen
  vertices; no joint-concavity claim is needed.
- Each directed gap occurs twice among the eight oriented triangular cycle
  products. Their AM--GM bound consequently supplies a corner exceeding
  `theta` from `16 product(U_i)>theta^4`.

## Code and record consistency

The sharp-envelope producer is byte-for-byte identical to the supplied
sharp-support report's `code/certify_sharp_envelope.py`. The independent
checker uses direct rational formulas and interpolation without importing
the producer; its degree-21 identity check for the squared-margin formula
covers the cancellation that leaves the recorded polynomial of degree 19.
The combined wrapper checks that both diagonal certificates share
`theta,beta,e,d,d0` with the envelope and aggregation parameters.

The stored summary hashes agree with all referenced JSON files.
The two envelope intervals are `[0,q]` and `[q,E]`, with 92 strictly positive
coefficients in total. The three pair intervals are `[0,d/4]`, `[d/4,d/2]`,
and `[d/2,d]`, with 57 strictly positive coefficients. The total is 149.
All table entries, displayed lower margins, and exact constants match the
stored rational certificates.

The minimum aggregation margin is attained at `(Delta,0,0,0)` and equals

```
1486573311269145365057768751 / 953674316406250000000000000000
```

as printed. The two final diagonal margins exceed `64/10^8` and
`133/10^8`, respectively. The independently implemented diagonal checker
was also reviewed by the audit agent and reported PASS.

## Reflected transfer and endpoint

The new analytic authorization is `Gamma=51691/25000=2.06764`. It exceeds
the separately certified finite depth `D0=529/256` by `987/800000`.
The reflected transfer uses

```
theta0 = 41/25
kappa  = 1653125/1654112
R      = 3538239/1000000
G      = 1061703/500000
R0     = 35379/10000
Rhat0  = 1854879/524288
C0     = 235747/500000
```

All four transfer inequalities have positive exact margins. The printed
corner and defect lower bounds are valid: their margins are greater than
`16/1000` and `223/10^6`. The finite alternative returns thresholds strictly above `theta0` and
`R0-1-D0`, so the transfer already excludes both of its conclusions. The original reflected-hull
proof's monotonicity in the contraction parameter remains valid with these
new constants.

The resulting endpoint is exactly

```
(12150000/27343)^(1/3)
```

and exact cubing verifies the bracket

```
7.63091656 < endpoint < 7.63091657.
```

Its comparison baseline is the strongest supplied sharp-support report,
whose endpoint is `(72900000/163723)^(1/3)`. The final text's numerical
decrease and interval-width percentage agree with these exact values.

## Attribution

The unified full-product rational convex dual and the positive lower cap
for the distinguished contact are correctly credited to the asymmetric
report, Sections 8--9. The sharp variance envelope, affine pair certificate,
and sixteen-vertex aggregation are correctly credited to the sharp-support
report. The contribution claimed by the final combination is the new
rational parameter certificate coupled to the stronger finite theorem,
not first discovery of those supplied analytic lemmas.
