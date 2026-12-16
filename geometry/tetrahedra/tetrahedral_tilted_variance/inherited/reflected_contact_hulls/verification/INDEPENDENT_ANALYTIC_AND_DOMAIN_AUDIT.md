# Independent analytic and domain audit

Audit scope: source-level mathematical review of the assembled manuscript
`research/manuscript/geometry.tex`, `support.tex`, `amgm.tex`, `gap.tex`, and
`finite.tex`, together with the inherited primary engine
`tetrahedral_support_coupling/code/verify_contacts.cpp` and its interface to
the fresh parameter choice. This audit does not report a new execution of the
finite traversal or a proof-assistant formalization. The primary execution,
parameter-specific arithmetic range audit, and record coverage remain separate
proof obligations handled by the finite-verification work.

## Conclusion

No mathematical error was found in the reviewed geometric reductions, support
and diagonal estimates, common-shift argument, or finite-domain/leaf logic.
The generic diagonal-cap formulation now present in `gap.tex` correctly
separates the algebra from the sufficient bound used in an earlier report.
The complete new theorem should remain conditional on successful completion
and exact coverage of the fresh 125-case run until that run finishes.

## 1. Minimum-enclosure position

A positive-volume convex body contains a positive-radius ball. The cone from
any enclosing tetrahedron vertex to a transverse radius-rho disk in that ball
has volume pi*rho^2*distance/3. Thus bounded-volume enclosures have bounded
vertices, which supplies the compactness needed for existence. The limit
cannot be degenerate because it contains the original body's interior.

In the facet-centroid argument, strict separation gives an affine function
f=sum d_j*y_j with f<=0 on K and sum_{j!=i}d_j>0. The perturbed inequality
is valid because (1+kappa*d_i)*y_i-kappa*f>=0 on K. Choosing kappa small
ensures all relevant 1+kappa*d_j remain positive, so the volume product
formula describes a genuine tetrahedron and strictly decreases the volume.

The normalized identities S=-3P, P subset K, z_i<=1, m(K)=27|P| and
V(K,P,P)=(1+sum a_i)|P| are consistent. In particular 3<=L<=r is justified.

## 2. Product-support point and tangent

The product maximum is positive because it is positive at the centroid of P.
The first derivative along each segment from the maximizer q_i gives
sum_{j!=i}x_j(x)/p_j<=3. This is valid even when the segment endpoint has a
zero coordinate: its coordinates stay positive near q_i, where the derivative
is taken. The three nonnegative coordinates and the tangent plane define an
enclosing tetrahedron of volume 27|P|*product(p_j). Minimum-enclosure position
therefore implies product(p_j)>=1. AM-GM gives sum(p_j)>=3 and 0<=d_i<=L-3.

The product-support points are not assumed to be opposite depth contacts.
The manuscript correctly distinguishes these two sets of points.

## 3. Inherited uniform contact slack

The proof in `support.tex` is valid, including its short derivative proof of
log(x)<=x-1-(x-1)^2/(2M) for 0<x<=M and M>=1. The needed original-contact
coordinate cap is established from the elementary corner inequality before
any interpolation.

Critical numerical/range facts:

- theta<=4107/2500 gives w_j<=111/50.
- 3<=L<=3.07 and product(p_j)>=1 give p_j<27/20, by monotonicity of
  u*(3.07-u)^2/4 above u=3.07/3.
- The capped contact variance is at most 3171/1250, because the maximizing
  vector is a permutation of (111/50,L-111/50,0) and its variance decreases
  on the whole L interval.
- Assuming g<2*t^2/11 gives sum(p_j-1)^2<1323/550000<1/400.
  Consequently p_j<21/20, justifying the second use of the logarithm bound.
- A=307/300, B=66591/12500, C=11/2, E=.07 satisfy
  C-B-2*A*E=2209/75000>0. Together with sqrt(B*C)<=(B+C)/2 this yields the
  required strict contradiction.
- t-2*t^2/11 is increasing on [0,.07], so the passage from t=L-3 to the
  fixed endpoint e is in the correct direction.

At e0=269/4096, d0=e0-2*e0^2/11=5987671/92274688, all range hypotheses hold.
Keeping the supplied 2/11 proof is a reasonable choice: it explains the
contribution of the compatibility attachment and independently authorizes the
new finite depth. No additional bootstrap simplification is needed for rigor.

## 4. New weighted-AM-GM diagonal estimate

The rearrangement step is valid because a contact vector in [0,M]^3 with sum
L has its smallest reciprocal dot product at (M,L-M,0) after sorting the p
coordinates decreasingly. The conditions M<3<=L and 3+e<2M ensure this vector
is feasible. The three-term AM-GM uses a1*a2=c^3 exactly; the other two AM-GM
terms have nonnegative coefficients because a1,a2<1.

Subtracting the resulting sum(p) lower bound from L is legitimate. The
function L-2*sqrt(C*(L-M)) is increasing for L>=3 whenever C<3-M, so replacing
L by 3+e enlarges the diagonal upper bound. The two rational root lower bounds
and the final rational diagonal upper rounding were verified with Python
Fraction arithmetic in `check_amgm_diagonal.py`. No numerical optimizer is a
proof dependency.

The original-depth cap w_j<=1+alpha_j<=443/200 requires
 theta<=196249/120000; it holds at the final theta=81753/50000. The inequality
must not be inferred solely from normalized/interpolated depth caps. The
assembled proof uses the original cap correctly.

## 5. Common-shift depth gap

The exact assumptions needed are 0<d<=e<=.09 and valid bounds 0<=d_i<=d for
all four product-support rows whenever 3<=L<=3+e. That diagonal premise may
be conditional on the target counterexample. It is not necessary to require
d>=f(e) from the older sufficient theorem. The assembled theorem correctly
uses the generic premise.

Let delta_i=d-d_i and h=e-d. Then row sums satisfy
3<=s_i<=3+h+delta_i, and every off-diagonal X_ij>.7. For the latter step,
u*(3.09-u)^2/4 is increasing on 0<=u<=.7, so a coordinate <=.7 would force
a product <=399847/400000<1.

The polynomial H_d(s)=1-d*s^2/3+d^2*s-d^3 is decreasing and concave on the
relevant segment. Its chord between 3+h and 3+e has slope
-b, b=2d+(2/3)d(e-2d). All factors X_ij-d are positive. Expansion therefore
justifies dropping terms of degree >=2 in delta and bounding linear
coefficients below by c=(.7-d)^2.

For u_i=A-b*delta_i+c*sum_{j!=i}delta_j, the bounds
B=H_d(3+e)>.7, c>=.61^2, 0<=b<=.2, and A+3*c*d<=1.2 are valid throughout
the parameter range. They make each partial derivative of log(product u_i)
strictly positive. Thus the product is minimized at delta=0 and the product
of all twelve directed gaps is at least A^4.

Each directed gap occurs exactly twice among the eight directed triangle
products on four vertices. AM-GM yields total at least 8A, and the four corner
determinants partition those eight terms. Thus one corner is at least 2A.
Positivity of all six gaps on each chosen triangle makes the corner theorem
applicable, even though the q_i were not global opposite contacts.

## 6. Corner construction

The normal-arc formula has the correct scale: the planar mixed area of two
segments is half their parallelogram area. Its projected-chain vectors
therefore telescope with the factor 1/2 used in the manuscript. Unique
endpoint minimizers eliminate endpoint atoms, and directions exposing a
vertex of P have zero mixed area.

For each triple of indices the three grouped arc vectors have determinant
(9/2)|P|^2 times the sum of the two directed three-cycles. The fourth group
is all remaining mass, so its normal vector is the negative sum of the other
three. All group weights are nonnegative, and support-function sublinearity
supplies the necessary upper budget.

When a gap vanishes, q_x -> q_x+epsilon*(v_m-v_x) increases every relevant
gap by epsilon. Those perturbed points may leave K, but the first mixed-volume
competitor inequality does not require containment of Q in K. Containment is
used only after taking the limit for the unperturbed triangle. This order of
steps is essential and is correctly stated.

The elementary one-contact corner uses any point with z_l=-a_l, a_l>=0;
it does not require it to be an original K contact. Since every coordinate
is <=1, one of the other two off-diagonal coordinates is nonnegative. The
six listed gaps are therefore all nonnegative, and the determinant is exactly
(1+a_l)*N_li. This justifies applying the lemma to interpolated contacts.

## 7. Pairwise defect construction

For each projected lower-left chain, the atom vector is
(y_s-y_{s+1})*u_i+(x_{s+1}-x_s)*u_j. The support identity is exactly
2*(coordinate increments)+8*det(p_s,p_{s+1}). The total linear increment
sum over all six chains is 4L. Since |P|=8/3 and the mixed-volume formula has
factor 1/3, the resulting identity is V(P,Q,Q)/|P|=L+sum A_ij, with no missing
factor of two.

The origin is in every coordinate-pair projection because P is contained in
Q. The oriented lower-left chain is counterclockwise, so each edge determinant
is nonnegative. Closing the convex chain by its chord gives
A_ij>=det(p0,pN)=a_i*a_j-xi_ij*xi_ji. Both estimates are necessary to obtain
the positive part.

The perturbation c_i -> c_i-4*epsilon*v_i decreases its own coordinate by
3*epsilon and increases its other coordinates by epsilon, so each contact
becomes the unique minimum of its designated coordinate. The perturbed hull
need not stay inside K; continuity is applied first to Q0=conv(P,contacts),
then monotonicity compares Q0 with K. This is valid for arbitrary chosen
contacts and handles ties and zero depths.

## 8. Finite domain and primary engine

The necessary row lower/upper bounds are correctly weakened by outward
rounding and different depth endpoints. The order a0>=a1>=a2>=a3 is safe
because all three complementary matchings and both rectangle orientations
are included in the 125 cases. Depth contraction uses only necessary
conditions; incomplete convergence affects efficiency, not coverage.

For the row polygons, the sum plane together with two independent active
inequalities enumerates all vertices, including segments and singleton sets.
The possible determinants have magnitudes 1,2,3; multiplying by 6 is exact.
All polygons are bounded by their coordinate bounds. Thus a vertex-empty
polygon is truly empty, and separate-affinity extrema are attained at row
vertices.

The reciprocal minimum-index set J is a matching. The exact algebra
 a_i*a_j-N_ij*N_ji = a_i*Y_ij+a_j*Y_ji-Y_ij*Y_ji
makes each raw subset defect separately affine in rows and affine in depths.
The combined polynomial uses fixed nonnegative weights and the factors
D0-a_m, which are strictly positive on every actual finite-domain point
because a_m<=sqrt(3*theta0)-1<D0.

The primary engine preserves the required existential/universal order:
one candidate must survive all row-vertex tuples. Lazy caching does not
change this. The cached last three-row cycle is updated whenever the omitted
fourth-row index resets, so reuse is consistent even after earlier candidates
stop partway through a cached block.

The depth minimum is an exact greedy linear allocation with capacity limits.
The unsorted shortcut drops those limits; its optimum is a lower bound, so
accepting a nonnegative shortcut is safe. The matching pure-defect row test
correctly reduces to at most 16 coordinate-endpoint combinations and the same
linear depth minimization. Unmatched rows contribute zero.

The direct N-bin defect test intentionally applies to the coupled branch,
not the larger independently relaxed row polygons. Its lower N endpoint is
 epsilon+max(-a_j,a_i-kappa*c_ij)
with safe outward bounds, intersected with the exact chosen bin. Product
maxima over interval rectangles are at the four endpoints, regardless of
sign. An empty interval certifies an empty branch; otherwise the sum of raw
matching lower bounds is valid. This is not an unjustified use of the larger
polygon envelope.

Closed binary depth subdivisions, all three possible minimum indices, and
all four minimum-value bins cover their parents. Ties and bin boundaries
are retained. The fourth depth need not be independently bisected: its sum
constraint already controls it, and an unresolved branch returns failure.
A node cap or recursion limit never creates a successful leaf.

For the fresh run, kappa=1 makes the uniform corner budget R0. The endpoint
formula evaluated at lambda=1 also equals R0, so taking the minimum of the
uniform budget and the maximum endpoint budget still equals R0, even though
the unused general formula is evaluated. After upward rounding the exact
threshold is tau0=ceil(QR0)^3/(27 Q^3). The fresh arithmetic audit must include
those evaluated general-budget intermediates; the manuscript correctly
states this obligation.

The alternative proved has outward thresholds tau0>theta0 and
C0>R0-1-D0. These are stronger than needed to exclude a target counterexample.
Using them in the final analytic transfer is safe. Logs alone are not a
mathematical verification of leaf arithmetic; the manuscript correctly
separates executed traversal from record consistency checks.

## Minor editorial observations

1. The shifted-gap proof could explicitly add that u*(3.09-u)^2/4 is increasing
   on [0,.7]. Its present implication is correct, but the extra clause makes
   the endpoint estimate easier to audit.
2. The pair-defect introduction says it is reconstructed in the 'retained-depth
   attachment' while citing `Coupling`. Replacing that phrase by
   'support-coupling attachment' or describing the inherited provenance more
   precisely would avoid an editorial ambiguity.
3. No second complete independent 125-case run is claimed by this audit.
   Selected native/GMP cross-checks should retain their actual scope.
