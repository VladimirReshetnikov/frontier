# Independent mathematical review of the final depth-cap argument

Reviewed 11 December 2026. This review concerns the new mathematical reduction,
its scalar interfaces, and the geometric lemmas inherited from the supplied
reports. It is not a proof-assistant formalization and does not itself replay
the 125-case finite contact forest.

## Result of the review

No logical defect was found in the new maximum-depth dichotomy, multiplicative
amplification, or their use of the inherited reflected-hull transfer. The final
rational parameters pass an independently implemented scalar checker. The two
new rational identities for the retained-mean variance factor and ordinary
product-loss factor were independently reconstructed by exact interpolation.

The reviewed target is

    theta = 216324158/132203125 = 1.636301396052476066...
    e = 1369/20000 = 0.06845
    d = 626243/10000000 = 0.0626243
    d_low = 124129/2000000 = 0.0620645
    d_special = 15097/250000 = 0.060388
    A = 81753/100000 = 0.817530
    b = 53/50 = 1.06
    z = 1/250 = 0.004.

The final upper endpoint is (729/theta)^(1/3), namely
(96376078125/216324158)^(1/3).

## 1. Inherited geometric reduction

The following points were checked directly against the supplied Local Envelopes
manuscript.

* The facet-centroid contact proof has the correct containment sign and volume
  derivative. Its compactness argument establishes existence of a minimum
  enclosing tetrahedron for a full-dimensional convex body.
* In minimum-enclosure coordinates, P is contained in K, K is contained in -3P,
  z_i <= 1 on K, and r = |K|/|P|. The enclosure ratio is 27/r.
* The mixed-area arc-sum identity produces the corner determinant with the
  claimed positive orientation. Zero gaps are handled by perturbation before
  passing to the limit. The perturbed triangle need not lie in K during the
  first, non-monotonicity part of the argument.
* The one-contact corner inequality applies to an arbitrary point with
  coordinate z_i=-alpha_i and gives

      z_j(c_i) <= min(1, theta/(1+alpha_i))

  under r^3 < 27 theta. If an off-diagonal coordinate is negative, its upper
  bound is automatic. Thus this statement remains valid for every original
  supporting contact.
* The paired-contact defect estimate uses a correctly oriented planar chain.
  Its unique-minimum perturbation and mixed-volume continuity justify arbitrary
  choices of contacts and degeneracies.
* In the reflected-hull transfer, the extra point used for the upper row cap
  belongs to K and has the stated coordinate offset 2(1-lambda)/3. The final
  defect expression is increasing over the required lambda interval because
  D_original < R-1.

The clipped complementary-pair bound is sharp under its scalar assumptions.
The present gain correctly comes from a larger authorized original depth,
rather than an unsupported strict improvement of that scalar bound.

## 2. Rowwise diagonal certificates and the new depth dichotomy

The weighted AM-GM diagonal proof is rowwise: for a fixed index i, it only needs
the off-diagonal coordinates of one actual depth contact x_i=0 to lie in
[0,M]. It does not need all four actual-contact rows to obey the same special
cap. This rowwise formulation is necessary when applying the special cap below.

Let alpha_i be the original depths, D=sum alpha_i, and a=max alpha_i. Under the
contradictory assumption L=1+D <= 3+e, D <= 2+e. Set

    a_star = 1393/1250 = 1.1144
    M = 277/125 = 2.216
    M_low = 2643/1250 = 2.1144
    M_special = 8641/5000 = 1.7282.

The universal cap follows from 1+alpha_j <= sqrt(3 theta) <= M.
If a <= a_star, every actual contact has x_j <= 1+alpha_j <= M_low, so every
support diagonal is at most d_low.

If a >= a_star, choose i with alpha_i=a. For j != i,

    x_j(c_i)
      <= alpha_j + theta/(1+a)
      <= D-a + theta/(1+a)
      <= 2+e-a_star + theta/(1+a_star)
      <= M_special.

Here a_star >= theta-1 licenses the displayed active one-contact cap, and the
function -a + theta/(1+a) decreases for a >= 0. All lower bounds x_j>=0 hold
by definition of the original depths. Thus the rowwise diagonal certificate
gives d_i <= d_special for this particular index.

Writing delta_i=d-d_i and S=sum delta_i, both cases yield

    S >= zeta := min(4(d-d_low), d-d_special)
              = 22363/10000000 = 0.0022363.

The exact special-cap margin at the final theta is greater than 0.00026549.
The universal cap margin M^2-3 theta exceeds 0.0017518. All three caps are
strictly between (3+e)/2 and 3, as required by the diagonal dual.

## 3. Multiplicative amplification

Let t_ij=p_ij-d>0 and G_ij=t_ij+delta_j. Suppose the certified row envelope gives
R_i=product_{j!=i} t_ij >= A-b delta_i. If t_ij <= h, then

    product_{i!=j} G_ij
      = product_i [ R_i product_{j!=i}(1+delta_j/t_ij) ]
      >= product_i [ (A-b delta_i)(1+delta_i/h)^3 ].

Each delta_i occurs in exactly three of the multiplicative correction factors.
Define F_h(t)=(A-bt)(1+t/h)^3. It is positive on [0,d]. Its logarithm is
strictly concave. It is increasing on [0,d] whenever

    3A > b(h+4d).

For a fixed sum S <= d, concavity puts the product of the four F_h(delta_i)
above its value at a simplex vertex with one delta equal to S and the other
three zero. That value is

    f_h(S) = A^3 (A-bS)(1+S/h)^3.

Let h=u-d, with the inherited global coordinate bound u=1.496491. If S>=z,
shrink the four deficits coordinatewise until their sum is z. Monotonicity
then gives product G >= f_h(z).

If S<=z, every row excess is at most q+z, where q=e-d. A local variance bound
W<=w g supplies

    p_ij <= u_z := 1+(q+z)/3+H,
    H^2 >= 2w(q+z)/3.

Put h_z=u_z-d. Apply the same product argument with h_z. The function F_hz is
increasing on [0,z], and zeta<=S<=z, so product G>=f_hz(zeta).

Consequently

    product_{i!=j} G_ij >= min(f_h(z),f_hz(zeta)).

There are eight oriented triangular cycle products, and every directed gap
occurs twice in their combined product. AM-GM therefore gives a corner
quantity at least 2[product G]^(1/4). To make it exceed theta, the two exact
acceptance tests are 16f_h(z)>theta^4 and 16f_hz(zeta)>theta^4.

The independent checker obtains the following positive margins:

    3A-b(h+4d)                       = 0.667164266
    3A-b(h_z+4z)                     > 1.2584353231
    16f_h(z)-theta^4                 > 0.0008724127861
    16f_hz(zeta)-theta^4              > 0.0006836823472.

These are decimal summaries of exact rational comparisons, not acceptance
criteria. The proof retains all multiplicative correction terms and does not
rely on checking only sampled deficit values.

## 4. Retained-mean variance and product-loss identities

For beta=5/2 and m in [1,307/300], put

    C(m)=m(1+beta m)^3-beta^2(1+beta m)
    D(m)=(1+beta m)^3-beta^3.

The centered-variance master inequality gives

    W <= [2(1+beta m)^3(m^2+m+1)/(3(C(m)-D(m)H/3))] g

when every centered coordinate is at most H. The new comparison bounds the
bracket by its value at m=1 for 0<=H<=1/2. Cross-multiplication produces a
polynomial J(m,H), affine in H, with J(1,H)=0. Therefore it suffices to check
the quotient J(1+t,H)/t at H=0 and H=1/2. Its degree is at most four.

The independent checker evaluates this quotient directly at five nonzero
rational nodes, solves its interpolation problem exactly, and converts the
result to Bernstein coefficients on [0,7/300]. All ten coefficients are
positive. This establishes the complete continuous interval, not merely its
interpolation nodes. Positivity of the denominator follows from its positive
value at m=1 and positive m derivative.

For the product-loss factor

    [beta^3(m^2+m+1)/3 + beta^2 w/2]/D(m),

the derivative has negative sign for m>=1,w>=0. An independent exact
interpolation reconstructs D'N-DN' as a polynomial in t=m-1, with
coefficients

    64625/64 + (18375/64)w,
    169625/96 + (13125/32)w,
    81875/64 + (9375/64)w,
    15625/32,
    15625/192.

All are positive. This justifies evaluating the factor at m=1 in the diagonal
certificate. The independent code imports none of the primary polynomial
implementations.

## 5. Exact saturation of the transfer condition

Let D0=8461/4096, Gamma=2+e=41369/20000, theta0=327/200, and
kappa=D0/Gamma=5288125/5295232. The final target is exactly

    theta = 2/3 + (theta0-2/3)/kappa.

Thus the closed scalar paired-excursion transfer margin is zero, rather than
positive. This is valid: the newly proved depth authorization is strict,
D_original>Gamma, so the actual contraction parameter lambda=D0/D_original
satisfies lambda<kappa. Since theta>2/3, the actual transferred excursion
bound is strictly less than theta0. The finite cap cover is therefore still
entered with the required strict inequalities.

Using R=3.53516 and G=2.11672, independent rational calculations give

    R^3-27theta                         > 0.0000161410752
    (G+3)^2-16theta                     > 0.0000012215603
    theta0-theta(1+2kappa)/3             > 0.0001627127938
    27theta0-[kappa R+(1-kappa)G]^3      > 0.03618365122
    R0-1-D0-[kappa^2(R-1)+D0(1-2kappa)] > 0.0003956757480.

All remaining transfer conditions have comfortable positive margins. The
finite contact theorem is used at its original parameters; no old forest is
being silently promoted to the new threshold.

## 6. Scope and reproducibility

The files accompanying this review are:

* check_amplification.py: standalone standard-library checker for the final
  depth caps, forced deficit, local coordinate bound and amplification tests.
* final_amplification_certificate.json: its exact successful output.
* audit_new_identities.py: independent interpolation reconstruction of the
  mean-retention and product-loss polynomial identities.
* new_identities_audit.json: all recovered coefficients and successful checks.

The row-envelope certificate and the three diagonal certificates are separate
proof components. The inherited finite theorem also remains a separate
component, with its own domain and arithmetic audit. This review does not
replace those checks or claim proof-assistant verification.

## 7. A further concrete research direction

The high-depth branch uses only one distinguished row. Its worst possible
special cap requires a large second original depth. That second depth then
improves the actual-contact cap in its own row through
alpha_j+theta/(1+alpha_i). A two-depth partition could retain this coupling and
force a larger total deficit S. This is a prospective refinement, not part of
the certified result.
