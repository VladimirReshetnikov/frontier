# Independent review of two-depth contact bounds and reflected transfer

Reviewed against the cubic-amplification source and the new frozen data.
The new geometry below is independently derived from the elementary corner,
paired-excursion, and supporting-depth inequalities. The scalar transfer is
independently recalculated by `code/verify_transfer_independent.py` using integer comparisons
and `fractions.Fraction` only. All stated scalar checks pass.

## 1. Ordered supporting depths

Write `a = alpha_0 >= b = alpha_1 >= alpha_2 >= alpha_3 >= 0`,
`D = sum alpha_i`, and `L = 1+D`. For each actual contact `c_i`,
`z_i(c_i)=-alpha_i`, `x_j(c_i)=z_j(c_i)+alpha_j >=0`, and the off-diagonal
coordinates sum to L. Under the target contradiction, set

    q(t) = min(1, theta/(1+t)),
    h(t) = min(theta, 2q(t)).

The elementary corner gives `z_j(c_i)<=q(alpha_i)`; every pair sum on K
is at least `1-theta`. Therefore

    z_j(c_i) >= 1+alpha_i-theta,
    z_j(c_i) >= 1+alpha_i-2q(alpha_i),

and hence `z_j(c_i) >= 1+alpha_i-h(alpha_i)`. In the present range
`1<theta<2`, `h(t)=theta` for t<=1 and `h(t)=2theta/(1+t)` for t>=1.
It is nonincreasing. Both `t-h(t)` and `t+h(t)` increase on t>=0:
for t>=1, the latter has derivative `1-2theta/(1+t)^2>0`.

The sum of any two depths is at most a+b. Thus each actual row has

    x_j(c_i) >= max(0, L-a-b-theta).

At the deepest contact, the other depths are at most b, and any one of
them is at least D-a-2b. Consequently

    x_j(c_0) <= b+q(a),
    x_j(c_0) >= max(0, 1+a-h(a), L-2b-h(a)).

At the second contact, every other depth is at most a; excluding that
contact and one tested coordinate leaves depths with sum at most a+b.
In particular the minimum remaining depth is at least D-a-2b. Thus

    x_j(c_1) <= a+q(b),
    x_j(c_1) >= max(0, 1+b-h(b), L-a-b-h(b)).

The last lower bound comes from
`1+b-h(b)+(D-a-2b)=L-a-b-h(b)`. Negative lower expressions cause no
problem because zero is retained.

## 2. Interval bounds used by the new certificate

Let a be in the closed interval [u,v], and set Gamma=2+e. Split at B=4/5.
The two cases `b<=B` and `b>=B` cover equality twice, which is harmless.
The high case is needed only for a>=B; clipping its interval's lower
endpoint to max(u,B) preserves the cover.

For the low case, `b<=min(v,B)`. The common cap and lower function are

    M = 1+v,
    m(L) = min(1/2, max(0,L-v-min(v,B)-theta)).

For the high case, `b<=bmax=min(v,Gamma-u)`: indeed b<=a<=v and
b<=D-a<=Gamma-u. Its common lower function uses bmax in place of min(v,B).
The high common cap is therefore valid without requiring b to equal B.

The deepest-row upper cap is the smaller of the inherited interval
cap and `B+q(u)` in the low case; the high case keeps the inherited cap.
The low-case new lower expression `L-2B-h(u)` is valid because b<=B,
a>=u, and h is nonincreasing. The inherited lower expressions
`1+u-h(u)` and `L-2v-h(v)` remain valid. Their maximum, then truncation
at 1/2, is the endpoint-normalizable lower function.

In the high case the second-row upper cap `v+q(B)` follows from
b>=B and q nonincreasing. Its lower function is

    min(1/2, max(0, 1+B-h(B), L-v-bmax-h(bmax))).

The last interval expression follows since a<=v, b<=bmax, and
`t+h(t)` increases, so `a+b+h(b)<=v+bmax+h(bmax)`.

Every lower function used here is the maximum of a zero function,
constants, and affine functions of L having slope 1, followed by
truncation at 1/2. It is nondecreasing and 1-Lipschitz. Thus both
m(L) and L-m(L) are nondecreasing. The rational endpoint comparison
weights `(M,Lstar-M-m(Lstar),m(Lstar))` inherit the fixed-weight tangent
bound with error `(Lstar-L)/ell`. Sorting the positive tilted
coordinates is allowed separately in every row. The weights need not
be feasible actual contact coordinates; nonnegative weights and the
extreme-coordinate bounds suffice for reciprocal majorization.

The exact primary/independent checkers must verify nonnegative endpoint
weights, coverage, each dual, the polynomial envelopes, and every vertex.
This note validates the geometric inference behind those checks; it does
not replace their arithmetic or the separate finite theorem.

## 3. General four-row deficit box

For each interval and branch let the all-row diagonal bound be d, and
let d0 and d1 be the effective deepest and second-row bounds. Taking
minima with d is legitimate, since both bounds apply simultaneously.
The second-row bound equals d in the low branch. Put

    delta_i = d - actual_diagonal_i.

The resulting box has floors `(d-d0,d-d1,0,0)` and common upper endpoint
d. The full row-gap expression is

    U_i = A-b_slope delta_i
          +(C-k delta_i) sum_{j!=i}delta_j
          +(ell-d) sum_{j<k, j,k!=i}delta_j delta_k
          + product_{j!=i}delta_j.

Here `b_slope` is the envelope slope, not the second original depth.
Each U_i is positive by the certified base and pair bounds, and is affine
in each single box coordinate. Thus log(product_i U_i) is separately
concave; minimizing one coordinate at a time proves the minimum occurs
at one of the 16 box vertices. This remains true with two nonzero floors.
The directed-cycle AM--GM argument and the corner-simplex theorem are
unchanged. The exact vertex tests therefore authorize D>Gamma.

## 4. Transfer constants and four inequalities

For the frozen main parameters,

    theta0 = 821/500,
    D0 = 529/256,
    Gamma = 103429/50000,
    kappa = 1653125/1654864,
    theta = 1018547758/619921875,
    R0 = 35393/10000,
    R = 3539995690201/1000000000000,
    G = 265902878571/125000000000.

The root bounds R0^3>27theta0, R^3>27theta, (G+3)^2>16theta,
and R>G hold by exact integer comparisons. The positive non-pair
margins are approximately

    Gamma-D0                         0.00217375,
    theta0-theta(1+2kappa)/3          0.0001250410482201927,
    27theta0-[kappa R+(1-kappa)G]^3   0.02808773924588204,
    (R0-1-D0)
      -[kappa^2(R-1)+D0(1-2kappa)]   0.0002968399708568915.

The paired margin is exactly zero by construction:

    theta0 = 2/3+kappa(theta-2/3).

This equality is valid. Analytic depth authorization is strict,
D_original>Gamma, so the actual lambda=D0/D_original is strictly less
than kappa. Since theta>2/3, the actual paired budget is strictly less
than theta0. The maximum with 1 in the clipping lemma is harmless
because theta0>1.

## 5. Geometric transfer checks

For F=-P/3, the mixed-volume identity is
`g_F=1+(1/3)sum b_ij`. The complementary-pair bound implies
`b+c<=4(sqrt(theta)-1)` by taking the mixing coefficient b/(b+c)
and using b,c<=1. Hence g_F<=4sqrt(theta)-3<=G.

For the reflected contact hull C_lambda, each contact has depth
lambda alpha_i, each pair excursion is exactly
`(lambda b_ij-(1-lambda)/3)_+`, and P subset C_lambda subset K.
The original one-contact corner lemma applies to any point in K with
a nonpositive designated barycentric coordinate; it does not require
that point to minimize that coordinate on all of K. Therefore its use
at `lambda p_i+(1-lambda)v_j` to obtain the finite row caps is valid.
The three resulting row caps imply the finite depth bound by summation.

For any contact triangle Q_m in C_lambda,

    3 cbrt(T_m) <= V(K,P,Q_m)/|P|
                 <=lambda r+(1-lambda)g_F
                 <kappa R+(1-kappa)G.

The strict inequality uses r<R, lambda<kappa, and R>G. The positive
corner margin therefore excludes every finite corner alternative.

The pair-defect bound and the outer Minkowski body give

    defect_sum <=lambda^2(r-1)+D0(1-2lambda).

Replace r by R, strictly. As a function of lambda the derivative is
`2lambda(R-1)-2D0`; it is positive for every lambda between the actual
D0/D_original and kappa because D_original<=r-1<R-1. Thus the strict
upper bound at kappa is legitimate even though that quadratic is not
increasing on all of [0,1]. The positive defect margin excludes the
finite defect alternative, whose outward threshold is at least
R0-1-D0.

No original minimum-enclosure assumption is incorrectly imposed on
C_lambda. Only the original body K is used in the corner competition,
and the pair-defect theorem needs only P subset C_lambda.

## Scope

No gap found in the new geometric lemmas, full-box amplification, or
reflected transfer. The exact analytic checks and the complete new finite traversal are
separate computational components; both have now passed, as documented
in PROOF_STATUS.md and their complete records. This is a mathematical
review, not a proof-assistant formalization.
