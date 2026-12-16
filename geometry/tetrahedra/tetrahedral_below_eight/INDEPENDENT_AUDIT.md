# Independent audit of the three-depth weighted-row proof

The C++ checker and the separately written Python checker were read independently
of the search and their mathematical conditions were checked. The Python checker
also completed its full exact traversal: 104,697 nodes, 52,312 proof leaves,
37 empty leaves, and maximum depth 25. Its node counts match the C++ checker.

## Geometric reduction

The contradiction is a physical minimum-enclosure configuration with
r^3 < 27*theta, where theta=149/100. The balanced selected points remain inside K;
their nonnegative depths have sum 2 and may be relabeled in decreasing order.
For i!=j, write Y_ij=xi_ij+a_j. Column-minimum bounds give Y_ij>=0. The
single-contact corner competitors give xi_ij<=min(1,theta/(1+a_i)). The
paired-excursion theorem gives xi_ij>=a_i+1-theta. Consequently every row belongs
to the polygon

    sum_{j!=i} Y_ij=3,
    max(0,1+a_i+a_j-theta) <= Y_ij <= min(1,theta/(1+a_i))+a_j.

Every all-contact triple is admissible because its six gaps are Y_ij>=0.
If T_m denotes the two directed cycle products on the three indices other than m,
then the corner-simplex inequality gives T_m<theta under the contradiction.

## Weighted polynomial and its minimization

Let w_m=max(0,1-a_m). At most one depth can exceed 1 because their sum is 2.
Since a_0 is the largest depth,

    sum_m w_m=2+max(0,a_0-1)>0.

Thus the contradictory configuration would satisfy

    F=sum_m w_m*T_m < theta*(2+max(0,a_0-1)).

For fixed depths, F is affine in each row separately: every monomial uses one
coordinate from each of three distinct rows. A separately affine function on a
product of compact polytopes has a minimum at a tuple of vertices. This follows
by choosing a vertex minimizer in one row at a time while fixing the other rows.

Each row polygon is a plane section of a box in three coordinates. Every vertex
has at least two coordinate bounds active. Enumerating all three choices of the
two coordinates, and both lower/upper choices for each, therefore covers every
vertex, including lower-dimensional or degenerate polygons. Duplicate descriptions
are harmless. A nonempty compact polygon always has a vertex, so an empty candidate
list certifies infeasibility of the row.

## Interval enclosures

For each depth box, the reciprocal upper bound is enclosed using the upper depth
endpoint for its lower value and the lower depth endpoint for its upper value.
Lower divisions round down; upper divisions round up. The constant 1-theta is
rounded in both directions before adding the relevant depth endpoints.

The two active coordinates of a vertex are enclosed by their corresponding bound
intervals. The third coordinate equals 3 minus their sum; its interval is then
intersected with the third coordinate's allowed range. A description is discarded
only when these intervals prove it infeasible throughout the box. Hence every
actual vertex at every depth vector in the box remains represented.

All candidate coordinate lower bounds are nonnegative. Using these lower bounds
and w_m_lower=max(0,1-a_m_upper) in the positive-coefficient cycle polynomial
therefore gives a valid lower bound for every represented vertex tuple.
The comparison target uses the upper bound
2+max(0,a_0_upper-1) for the total weight. Passing the comparison for every tuple
proves the needed inequality for every real configuration in the box.

## Independent algebraic comparison

The C++ implementation sums the four weighted cycle polynomials directly.
The Python implementation groups terms by the fourth row t. With the first three
rows denoted x,y,z, it evaluates

    base=w3*(x1*y2*z0+x2*y0*z1),
    c0=w2*x1*y3+w1*x2*z3,
    c1=w2*x3*y0+w0*y2*z3,
    c2=w1*x3*z0+w0*y3*z1,
    F_lower=base+c0*t0+c1*t1+c2*t2.

Expanding these expressions gives exactly the direct four-cycle sum.
The threshold has four powers of the endpoint scale: each weighted cycle has
one weight and three row coordinates. All integer cross-multiplications match
that scale.

## Tree coverage and implementation limits

The initial depth box contains every sorted nonnegative depth vector of total 2.
Contraction preserves every such vector and also uses the necessary one-contact
condition (1+a_i)^2<=3*theta. Only the first three depths are bisected; the fourth
is constrained by their total. Both closed children share the split endpoint,
so no real point is lost. The code fails explicitly on a depth or resolution
limit instead of accepting an unresolved box.

The complete tree identity nodes=2*(proof_leaves+empty_leaves)-1 is checked.
The endpoint scale 2^24 is a representation of interval endpoints, not a grid
restriction on the quantified real parameters. At the fixed threshold and scale,
the largest C++ intermediate expressions are well within signed 128-bit range.
The Python checker uses unbounded integers and rejects execution with assertions
disabled. No floating-point operation participates in a proof comparison.

No error was found in the mathematical reduction, the vertex enumeration, the
outward rounding, the weighted polynomial, or the full-domain traversal.
