# Independent source-level geometric audit

Scope: the reflected-contact-hulls and shifted-contacts supplied manuscripts,
particularly their foundational mixed-volume geometry and reflected-hull
transfer. This audit is a mathematical source review. It is not a rerun of the
finite forest and not a proof-assistant verification.

## Conclusion

No mathematical gap was found in the reviewed foundational arguments. The
most delicate limiting, normalization and monotonicity steps are recorded
below so that the scope of this conclusion is clear.

## Minimum-enclosure position

A fixed ball inside the body and the cone from an enclosing-simplex vertex
to a perpendicular central disk bound each vertex whenever the enclosure
volume is bounded. This provides the needed compactness. Strict separation
of a missing facet centroid gives a facet perturbation with volume factor
`product(1+epsilon*d_j)^(-1)<1`. The perturbation remains a tetrahedron for
sufficiently small epsilon. This establishes the facet-centroid contacts.

After affine normalization, the stated barycentric coordinates satisfy
`P subset K subset -3P={z_i<=1}` and `m(K)=27|P|`. The support formula gives
`V(K,P,P)/|P|=1+sum alpha_i=L`; minimality of the opposite supporting
tetrahedron gives `L>=3`, while mixed-volume monotonicity gives `L<=r`.

## Corner-simplex theorem

The planar mixed area of two segments is half the area of their
parallelogram. Consequently the factor one half in the normal-arc
telescoping computation is correct. On a selected triangle, strict positive
coordinate gaps make each chosen point the unique minimizer of its
designated coordinate. The three corresponding arc groups are disjoint;
all remaining atoms belong to the fourth group.

The three group vectors have determinant `(9/2)|P|^2` times the sum of the
two directed triangle products. Their vector sum, including the fourth
group, is zero. Support-function subadditivity and the four-normal volume
formula give the claimed competitor. If a gap vanishes, moving the three
points outward temporarily is legitimate: the first competitor inequality
does not need their containment in K. Continuity is applied before using
containment for the original triangle.

The elementary one-point/two-vertices version requires only a point in K
with the chosen coordinate nonpositive. It does not require that point to
be an original coordinate minimum of K. Thus it can be used for the
interpolated point in the row-cap transfer. The bound `z_j<=1` guarantees
another off-diagonal coordinate is nonnegative, as required for the six
corner gaps.

## Complementary excursion constraints

For a negative pair sum, both complementary barycentric coordinates are
positive because each is at most one. This justifies the facet enumeration
of the five-point hull. The matrix coefficients may contain negative
numbers, but the construction itself groups actual facets with
nonnegative weights; this distinction is correctly observed in the source.
The determinant of the induced three-dimensional quotient is the displayed
pair-block determinant because the four-coordinate map fixes the
one-dimensional relation among the original normals.

A convex combination of two grouped facet measures still has zero vector
sum and a support budget at most `3|K|`. It need not be asserted to equal
the mixed area measure of an auxiliary body. The four-normal argument uses
only those two properties. Since the two pair-block deformations are
disjoint, their determinant factors as stated.

## Pair-defect theorem

The projected lower-left chain, oriented from the leftmost contact to the
lowest contact, follows the counterclockwise boundary of a convex polygon.
The origin lies in that projection because P is included. Therefore every
edge determinant is nonnegative. Closing the chain by its chord gives a
second inequality via the shoelace formula. Both facts are needed to obtain
the positive part of the contact determinant.

The support identity has linear part twice the coordinate increments and
determinant part eight times the edge determinant. Summing the increments
over all six pairs gives `4L`. With `|P|=8/3` and the factor one third in
the mixed-volume support formula, this gives exactly
`V(P,Q,Q)/|P|=L+sum A_ij`, with no missing factor.

For arbitrary chosen contacts, the outward perturbation changes the
designated coordinate by `-3 epsilon` and the others by `+epsilon`, making
every minimum unique. The perturbed hull can leave K because continuity
returns first to `conv(P,contacts)`; only then is mixed-volume monotonicity
used to compare with K.

## Reflected-hull transfer

The reflected simplex F is contained in P. The inclusions
`P subset C_lambda subset B_lambda subset K` follow from their definitions.
Its coordinate minima are `-lambda*alpha_i`, attained at the chosen
contacts. The minimum of a pair sum on F is one third and on P is zero,
so the excursion of C_lambda is exactly
`max(0,lambda*b-(1-lambda)/3)`.

The scalar pair-transfer inequality is sound. Moreover it is sharp under
only the original scalar complementary-excursion assumptions: the endpoint
case `b=theta-1,c=0` attains its bound. Any improvement of that uniform
inequality would need additional geometry or a more detailed finite cover.

The transformed row cap is obtained by replacing the reflected facet
centroid with the corresponding vertex of P. That increases the relevant
off-diagonal coordinate by `2(1-lambda)/3` while preserving the designated
negative coordinate. The elementary corner bound therefore applies.

The corner budget uses the selected contact triangle inside
`lambda K+(1-lambda)F`. The defect budget uses the larger
`B_lambda=lambda K+(1-lambda)P`. These are different, legitimate uses of
monotonicity. After substituting `lambda=D0/A`, the defect-bound derivative
is positive from the actual lambda up to kappa because
`lambda*(R-1)>D0`, a consequence of `1+A<=r<R`.

## Finite theorem interface

The actual finite alternative has outward thresholds `tau0>theta0` and
`C0>R0-1-D0`. Weakening its conclusions to theta0 and the unrounded defect
budget is logically safe, but the actual thresholds can also be retained
to obtain additional scalar margin. This audit does not independently
reconstruct all finite proof leaves; source logic, executed records,
parameter-specific integer bounds and independent arithmetic checks remain
distinct proof obligations.

## New analytic refinements supplied separately

`shifted_product_generalized.md` proves a cubic-deviation bound with an
imperfect product constraint, the improved shifted-product identity and a
sharper sufficient condition for monotonicity of the four-row product.
`check_shifted_product.py` verifies its stated rational specialization.

## Audit of the final beta = 5/2 analytic direction

The global-coordinate, variance, product-loss and diagonal routines in
`code/check_beta25_dual.py` and `code/certify_dual.py` were
reviewed and executed. All exact rational checks passed at

    beta=5/2, E=7/100, ell=629373/10^6, upper=1496491/10^6,
    W0=571801/100000, c0=62131/50000,
    e=68193/10^6, d=312107/5,000,000, theta=81809/50000.

The tilted coordinate-bound function is increasing up to the arithmetic
mean and decreasing thereafter by strict concavity of
`log(p/(1+beta*p))`. Its endpoint tests are therefore sufficient.

The centered-variance identity, obtained by expanding the transformed
product inequality, has the correct signs and scale. The cubic centered
term is bounded above by `H*W/6`, and its multiplier is positive.
Replacing the relevant factors by their endpoint bounds therefore gives
the stated variance coefficient. The local bootstraps remain valid
uniformly on every interval because they use its upper endpoint and
retain the minimum of all previously proved variance coefficients.

For the tilted dual, assuming a diagonal exceeds d implies that its
off-diagonal sum excess is less than q=e-d. This licenses the local
product lower bound before deriving the contradiction. The reciprocal
tangent at an actual depth contact is at most `3-beta*d_i`. After the
three AM-GM estimates, moving the diagonal terms to one side produces
the denominator `1+beta*mu`, exactly as in the code. The monotonicity
in L is justified by `(1-a2)*mu<3-M`. The resulting diagonal bound is
approximately `0.06242112499137`, strictly below `d=0.0624214`.

### Direct local shifted envelope

The algebra in `code/check_local_envelope.py` was independently
reviewed, and its exact rational verifier was executed at the current
parameters `A=818091/10^6`, `b=28/25`. It returned PASS with nine cells,
maximum adaptive depth six, and a smallest Bernstein coefficient about
`0.0001628790102430832`.

Let `s=3+g` and `D(s)=(1+beta*s/3)^3-beta^3`. The transformed product
constraint is exactly

    D(s)*P3 >= 1+beta*s+beta^2*P2,

where `P2=sum p_j*p_k=s^2/3-W_actual/2`. A uniform local variance
coefficient W gives `P2>=s^2/3-W*g/2`. Because the independently checked
coefficient `beta^2-d*D(s)` is positive throughout `[0,E]`, this lower
bound can be substituted into

    product(p_j-d) >=
       [1+beta*s+(beta^2-d*D(s))*P2]/D(s)+d^2*s-d^3.

The polynomial constructed by the verifier is D(s) times the difference
between this lower bound and the desired constant/linear envelope.
Consequently nonnegative Bernstein coefficients suffice on each cell.
The power-to-Bernstein conversion formula is correct, and the stored
adjacency assertions together with endpoints 0 and E prove coverage.
The split at q separates the constant lower bound A from
`A-b*(g-q)`. The rational acceptance tests do not depend on the decimal
display of the coefficients.

This execution uses the root's existing checker; it is a fresh execution
and source-level algebraic audit, not an independently implemented second
Bernstein checker.
