# Analytic proof review

## Reviewed assertion

At beta = 13/5, e = 86/1250, and theta = 40694834/24796875,
a body in minimum-enclosure position with r^3 < 27 theta cannot have
D_original <= 2+e. The independent audit covers all 29 depth profiles
and reconstructs every exact certificate used to reach the contradiction.

This is an independent implementation and mathematical consistency review
within the present research work. It is not a proof-assistant formalization
or a report of external peer review.

## The real depth domain

Let a = max(alpha_i), D = sum(alpha_i), and L = 1+D.
Minimum-enclosure position gives D >= 2; the elementary one-contact corner
bound gives 1+a <= sqrt(3 theta). Consequently

    1/2 <= a < 49/40.

The 29 adjacent closed intervals [n/40,(n+1)/40], n=20,...,48, cover this
entire range. Closed boundaries introduce harmless overlap, not gaps.
All this is checked using exact rational inequalities, including
(1+49/40)^2 > 3 theta.

## Common cap

For a profile [u,v], every actual depth contact has off-diagonal coordinate
at most 1+v, because z_j <= 1. The global elementary-corner cap also gives
sqrt(3 theta). The recorded cap M is checked either to exceed 1+v or to
satisfy M^2 >= 3 theta. Any additional upward relaxation remains valid.
The cap is chosen with M < 3 and 2M > L_star = 3+e.

## Distinguished upper cap

At an actual contact in the maximum-depth direction, let c(a) =
min(1,theta/(1+a)). Its remaining x-coordinate satisfies

    x_j <= min(a,D-a)+c(a).

The functions a+c(a) and Gamma-a+c(a), with Gamma=2+e, are respectively
increasing and decreasing on the relevant domain. The global peak of
their minimum is at Gamma/2. Thus each of the following is a valid upper
bound, and so is their minimum:

    Gamma/2+c(Gamma/2), v+c(v), Gamma-u+c(u).

The recorded distinguished cap M_s is at least this minimum. Raising it
to the recorded convenience floor is a valid relaxation.

## Distinguished lower cap

Each of the five terms in the maximum below is a valid lower bound for
every distinguished off-diagonal coordinate:

    0,
    5/3-theta,
    1+u-theta,
    1+u-2c(u),
    3-2v-theta.

The paired-excursion estimate yields x_j >= a+alpha_j+1-theta.
Using a+alpha_j >= D/3 >= 2/3 gives the second term; dropping alpha_j
and using a>=u gives the third. Subtracting the upper estimates for the
two other off-diagonal coordinates from their sum L gives
x_j >= 1+a+alpha_j-2c(a), which implies the fourth. Finally,
a+alpha_j=D-(the other two depths)>=2-2v gives the fifth.
Taking the maximum is valid; the chosen m is allowed to be smaller.
No claim about simultaneous sharpness of these estimates is needed.

## Moving from actual contacts to tilted diagonals

For ordered positive tilted coordinates p1>=p2>=p3, the common capped
reciprocal minimum is attained at (M,L-M,0). For the distinguished lower
and upper caps it is attained at (M_s,L-M_s-m,m).
The endpoint checks at L=3 and L=L_star prove these are feasible for the
entire L interval. Equivalently, the lower functional bound follows by
summation by parts from the bounds on the first and first-two cumulative
masses, so no unproved coordinate arrangement is being assumed.

The fixed endpoint weights at L_star differ from those at the actual L
only in their middle coordinate, by L_star-L. Since p2>=ell, this changes
the tangent budget by at most (L_star-L)/ell. Both dual certificates use
ell=31/50 and u=8/5. Their two global transformed-product barriers are
checked exactly. Their multipliers satisfy 0<mu<ell and nu>0.
These facts justify the monotonicity in L and the diagonal contradiction
in the rational convex-dual lemma.

The actual depth contacts and the tilted maximizers are different point
selections. The proof only transfers the tangent inequality between them;
it does not identify the points or apply actual-contact caps directly to
the tilted coordinates.

## Shifted products and amplification

The sharp transformed-product and centered-moment estimates give the
casewise shifted envelope on [0,q] and [q,E], with q=e-d and E=7/100.
The independent checker reconstructs all five envelope polynomial
families directly, verifies their degrees and full interval covers, and
recovers their Bernstein coefficients by exact rational interpolation.
All coordinate, monotonicity, and squaring-sign conditions are checked.

The same independent process reconstructs the affine pair coefficient
C-k delta and its continuous-domain polynomial barrier. Its row lower
bound and coefficient are strictly positive over the whole [0,d].

For each case, the exact box is

    delta_0 in [d-d_special,d], delta_1,delta_2,delta_3 in [0,d].

Every row lower bound U_i is positive and affine in any one deficit when
the others are held fixed. Thus log(product U_i) is separately concave,
so its minimum occurs at one of the 16 box vertices. Joint concavity is
not asserted or needed. All 464 vertices satisfy
16 product U_i > theta^4. The directed-cycle AM-GM and the corner-simplex
inequality then give the required contradiction.

## Boundary of this component

The audit establishes the analytic depth authorization. The complete
finite contact theorem at theta0=41/25 and the reflected contact-hull
transfer must also be checked to obtain the final universal volume
bound. They are separate deliverables handled by the main proof.
No incomplete run, numerical sample, floating-point optimizer, or plot
is accepted as mathematical evidence by this component.
