# Depth dichotomy, exact duals, and transfer

This note states the new geometric implication used by the portable analytic
certificate. The full finite contact alternative remains a separate dependency.

## Selected parameters

All displayed terminating decimals are exact rational values.

| Symbol | Exact value | Decimal |
|---|---|---|
| beta | 13/5 | 2.6 |
| E | 7/100 | 0.07 |
| e | 214/3125 | 0.06848 |
| theta_0 | 819/500 | 1.638 |
| D_0 | 8465/4096 | 2.066650390625 |
| theta | 16257362402/9919921875 | 1.6388599231785785... |
| a_* | 4619/5000 | 0.9238 |
| coordinate lower ell | 5/8 | 0.625 |
| coordinate upper u | 1503/1000 | 1.503 |
| d | 1247791/20000000 | 0.06238955 |
| d_L | 6072373/100000000 | 0.06072373 |
| d_S | 278633/5000000 | 0.0557266 |
| A | 408799/500000 | 0.817598 |
| b | 549/500 | 1.098 |
| C | 751/1000 | 0.751 |
| k | 6 | 6 |

Write L_*=3+e. For the original body in minimum-enclosure position, let
alpha_i=-min_K z_i, x_i=z_i+alpha_i, D=sum_i alpha_i, and L=1+D.
Assume the counterexample r^3<27 theta and L<=L_*.
At an actual contact c_i, x_i(c_i)=0. The four tilted points q_i maximize
exp(-beta x_i) product_{j!=i} x_j. Their diagonals are d_i=x_i(q_i), and
p_ij=x_j(q_i)>0.

## The two geometric cases

Let a=max_i alpha_i and choose row zero attaining it.

The one-contact corner inequality gives 1+alpha_j<=sqrt(3 theta), and
z_j<=1 on the whole body. Hence every actual contact coordinate satisfies

    x_j(c_i) <= M = 11086681/5000000 = 2.2173362.

The exact strict margin M^2-3 theta is checked by verify_duals_transfer.py.
The uniform dual gives 0<=d_i<=d for all four rows.

### Case I: a <= a_*

Every actual contact has x_j<=1+alpha_j<=1+a_*=:M_L=9619/5000.
The low-depth dual therefore gives d_i<=d_L for every row. In terms of
nonnegative diagonal deficits delta_i=d-d_i, this is the box

    [d-d_L,d]^4, with d-d_L = 0.00166582.

### Case II: a >= a_*

The paired-excursion inequality z_0+z_j>=1-theta at c_0 gives

    x_j(c_0) >= alpha_0+alpha_j+1-theta
              >= a_*+1-theta =: l_S > 0.

The upper cap established in the sharp-supports report gives

    x_j(c_0) <= M_S := (2+e)/2 + theta/[1+(2+e)/2].

For completeness, alpha_j<=alpha_0 implies alpha_j<=D/2. The elementary
corner bound gives x_j<=alpha_j+min(1,theta/(1+alpha_0)), which is at most
alpha_j+min(1,theta/(1+alpha_j)). The latter function is increasing for
alpha_j>=0: it has derivative one on the branch where the minimum is one,
and derivative 1-theta/(1+alpha_j)^2>0 on its reciprocal branch. Since
D>=2 and theta<2, at D/2 the reciprocal branch is active. Increasing D
from its actual value to 2+e yields M_S.

Sort the tilted coordinates p_1>=p_2>=p_3. For an actual sum L in [3,L_*],
the vector

    w(L) = (M_S, L-M_S-l_S, l_S)

minimizes sum_j w_j/p_j under l_S<=w_j<=M_S and sum w_j=L.
This follows by moving mass toward the largest p_j. Feasibility throughout
the entire L interval follows from the exact endpoint checks

    3-M_S-2 l_S > 0,
    2 M_S+l_S-L_* > 0.

The tilted tangent inequality gives sum_j w_j(L)/p_j<=3-beta d_0.
Since w(L_*)-w(L)=(0,L_*-L,0), the fixed rational weights at L_* satisfy

    sum_j w_j(L_*)/p_j <= 3-beta d_0 + (L_*-L)/ell.

The special dual therefore gives d_0<=d_S. After relabeling, the deficit
box is

    [d-d_S,d] x [0,d]^3, with d-d_S = 0.00666295.

The index chosen for the distinguished row may depend on the body. All
subsequent inequalities are invariant under relabeling, so this is harmless.
The actual contact c_0 and its tilted support point q_0 are never identified.

## Rational dual lemma

For any of the three cases, the fixed nonnegative weights omega have sum
L_*. The coordinates are in [ell,u]; the transformed product condition is

    product_j [(1+beta (L-a)/3) p_j/(1+beta p_j)] >= 1,

and the normalized tangent inequality is

    sum_j omega_j/p_j <= 3-beta a+(L_*-L)/ell.

Choose positive rational tangent points t_j and positive rational mu,nu,
with mu<ell. Define

    eps_j = 1-mu omega_j/t_j^2-nu/[t_j(1+beta t_j)],
    eta = sum_j eps_j [(ell if eps_j>=0 else u)-t_j],
    T = product_j[(1+beta t_j)/t_j] / [1+beta(L_*-d_*)/3]^3,
    C_* = sum_j t_j + mu sum_j omega_j/t_j + eta
          -(L_*-d_*)-mu(3-beta d_*).

Then C_*+nu(1-1/T)>0 implies a<=d_*.

Proof: each H_j(v)=v+mu omega_j/v+nu log((1+beta v)/v) is strictly convex.
Its tangent lower bound at t_j, plus ell<=p_j<=u, gives the eta correction.
The transformed product and normalized tangent bound give an upper bound
on sum H_j(p_j). This upper bound increases strictly with L because mu<ell,
and decreases strictly with a. Thus a>d_* would imply C_*+nu log T<0.
The inequality log T>=1-1/T yields the contradiction. All acceptance tests
are rational; no logarithmic approximation is used.

The checker reconstructs mu and nu by solving exactly the stationarity
conditions for j=1 and j=3; the residual at j=2 is included in eta. Tangent
points need not be feasible triples and need not satisfy exact stationarity.
Their numerical discovery is irrelevant once the rational inequalities pass.

The exact margins are recorded in duals_transfer_certificate.json. Their
approximate values are 1.887967728e-7, 2.066188086e-7, and 2.022191120e-7
for the uniform, low-depth and distinguished rows respectively.

## Envelope and full gap expansion

The sharp-supports polynomial criteria establish

    product_{j!=i}(p_ij-d) >= A-b delta_i,
    (p_ij-d)(p_ik-d) >= C-k delta_i,
    p_ij-d >= ell-d > 0.

The first implication uses row excess g_i=L-3-d_i<=q+delta_i,
q=e-d. The actual gaps are G_ij=p_ij-d+delta_j. Expanding a row product
and retaining every degree gives

    product_{j!=i}G_ij >= U_i,
    U_i = A-b delta_i +(C-k delta_i) sum_{j!=i}delta_j
          +(ell-d) sum_{j<k, j,k!=i}delta_j delta_k
          +product_{j!=i}delta_j.

Every U_i is positive and affine in each individual deficit. Consequently
log(product_i U_i) is concave separately in each variable. Successive
endpoint reduction proves that its minimum over either box occurs at one
of that box's sixteen vertices. The exact checks give

    min_caseI [16 product_i U_i-theta^4] > 1648/1000000,
    min_caseII[16 product_i U_i-theta^4] > 2624/1000000.

The eight oriented triangle products contain every directed gap twice.
AM-GM therefore yields max_m T_m >= 2(product_{i!=j}G_ij)^(1/4)>theta.
The corner-simplex inequality contradicts r^3<27 theta. Thus

    D_original > Gamma=2+e=6464/3125.

The sharp envelope certificate consists of two intervals and the pair
certificate of three intervals. All coefficients are rational; a separate
implementation recovers them by rational interpolation before checking the
same continuous inequalities. This is not grid sampling.

## Final transfer

For the new finite base theta_0=819/500 and D_0=8465/4096, let

    kappa=D_0/Gamma=26453125/26476544,
    R=176850057/50000000,
    G=106035929/50000000,
    R_0=8841/2500.

The target is chosen at the exact paired-budget endpoint:

    theta=2/3+(theta_0-2/3)Gamma/D_0,
    2/3+kappa(theta-2/3)=theta_0.

Equality in this scalar comparison is valid: the actual original depth is
strictly larger than Gamma, so the actual contraction lambda=D_0/D_original
is strictly smaller than kappa. This supplies the needed strict excursion
inequality.

The other transfer margins are strictly positive:

| Margin | Certified decimal for orientation |
|---|---:|
| R^3-27 theta | 0.000000012654151628... |
| (G+3)^2-16 theta | 0.000000004699961034... |
| theta_0-theta(1+2 kappa)/3 | 0.000106478391579... |
| 27 theta_0-[kappa R+(1-kappa)G]^3 | 0.023781729052480... |
| R_0-1-D_0-[kappa^2(R-1)+D_0(1-2 kappa)] | 0.000228943245572... |

The finite computation uses Rhat=3708185/1048576,
tau_0=Rhat^3/27 and C_0=1879/4000. Its outward thresholds are strictly
larger than theta_0 and R_0-1-D_0 respectively. The analytic certificate
checks these comparisons, but completion of the finite theorem requires
its full independent set of execution and arithmetic records.

Conditional only on that completed finite theorem, this proves

    v_* <= [7231623046875/16257362402]^(1/3),
    7.633585326628 < upper endpoint < 7.633585326630.

The unchanged cube lower endpoint remains 9/2.
