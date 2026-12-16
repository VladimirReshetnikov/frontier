# Independent audit: the weighted depth proof at theta = 149/100

## Geometric inputs

The minimum enclosing tetrahedron supplies an inscribed facet-centroid tetrahedron `P`, with `m(K)=27|P|`. Opposite contact depths have sum at least two. Moving each contact toward its corresponding facet centroid of `P` produces four points `c_i` in `K` with designated nonnegative depths `a_i`, sum exactly two, and barycentric inequalities `-a_j≤z_j(c_i)≤1`.

The individual pair-deformation theorem in the newly supplied paired-excursions report is sound. A grouping of facet area vectors of `conv(P,q)` has determinant `(9/2)|P|^2(1+b)` for a pair excursion `b`. Therefore `1+b≤r^3/27`, where `r=|K|/|P|`. Under the contradiction `r^3<27 theta`, this implies `z_j(c_i)>a_i+1-theta` for each off-diagonal coordinate.

The corner-simplex inequality and its one-point/two-vertex instance are also sound. Under the same volume contradiction, every contact triangle has corner value `T_i<theta`, and `z_j(c_i)<theta/(1+a_i)`. Relaxing all strict coordinate inequalities to non-strict ones is valid.

## The four independent row polygons

Set `Y_ij=z_j(c_i)+a_j` for distinct indices, and `Y_ii=0`. Every row sums to three. For fixed depths, its feasible region is contained in the polygon

`sum_{j!=i}Y_ij=3`,

`max(0,1+a_i+a_j-theta)≤Y_ij≤a_j+min(1,theta/(1+a_i))`.

The rows can be relaxed to vary independently in these four polygons. Ignoring geometric compatibility among the rows enlarges the domain and therefore is safe for a universal lower bound.

## Weighted objective

Let `T_i` be the sum of the two directed triangle products on the three indices other than `i`. Define

`w_i=max(0,1-a_i)` and `F=sum_i w_i T_i`.

For fixed depths, the weights are fixed and nonnegative. Each triangle product uses one coordinate from each of three distinct rows. Consequently `F` is affine separately in every entire row. Its minimum on the product of the four compact row polygons is attained at a product of polygon vertices: minimize successively in one row at a time while fixing the others.

Every row-polygon vertex has at least two coordinates at endpoints of their coordinate intervals. Otherwise two coordinates would both be strictly between bounds; increasing one and decreasing the other by a sufficiently small amount in either direction would preserve the row sum and all bounds, contradicting extremality. This argument includes degenerate polygons.

With sorted nonnegative depths of sum two, at most `a_0` can exceed one. Hence

`sum_i w_i=2+max(0,a_0-1)≥2`.

The finite calculation proves `F≥theta*sum_i w_i`. On the other hand, a geometric counterexample would have all `T_i<theta`, so `F<theta*sum_i w_i`, a contradiction.

## Continuous interval vertex enumeration

The depth search uses four intervals intersected with the sorted sum-two simplex and subdivides only the first three coordinates. This covers a three-dimensional continuous domain, not a set of grid points. The fourth coordinate is enclosed using the exact sum identity.

For each depth box, the lower and upper endpoint functions of every row-coordinate interval are themselves enclosed by outward rational bounds. The cap `min(1,theta/(1+a_i))` decreases with `a_i`, so its lower enclosure uses the upper depth endpoint and rounds down, and its upper enclosure uses the lower depth endpoint and rounds up.

There are twelve choices of two coordinate positions and lower/upper endpoint choices. Their residual third coordinate is enclosed using the exact row sum. An endpoint pattern is discarded only if this residual interval cannot meet the allowable third-coordinate interval. Every actual polygon vertex for every feasible depth vector in the box is therefore retained by some pattern.

The program stores only a coordinatewise lower representative for each pattern. These representatives need not satisfy the row-sum equation or themselves be feasible polygon vertices. This is intentional: the polynomial `F` has nonnegative coefficients in row entries and weights, so evaluating at coordinatewise lower representatives and lower weights gives a valid lower bound at each actual product of vertices. The target uses an upper bound for `sum_i w_i`. The comparison therefore proves the desired inequality simultaneously for every actual depth vector and row tuple in the box.

## Arithmetic and coverage audit

All depth-contraction rules follow from nonnegativity, ordering, the exact sum two, and the necessary one-point inequality `(1+a_i)^2≤3 theta`. The latter also follows directly from nonemptiness of the row polygon, since `1+a_i≤3 min(1,theta/(1+a_i))`.

Lower endpoint divisions round down and upper endpoint divisions round up, preserving arbitrary real depths. Integer split points give closed children whose union is the complete parent interval. Failure at the depth limit or endpoint resolution limit is reported as failure, never accepted.

The Python verifier uses arbitrary-precision integers. Its regrouped polynomial coefficients match the direct four-triangle expansion. The C++ implementation's largest products at denominator `2^24` remain below approximately `2^112`, within signed 128-bit range; the independent Python run additionally removes fixed-width arithmetic from the trust basis.

## Executed verification

The independent Python verification accepted the complete proof with:

- threshold `149/100`;
- endpoint denominator `2^24`;
- 104,697 nodes;
- 52,312 proof leaves;
- 37 empty leaves;
- maximum subdivision depth 25.

These counts agree with the direct C++ implementation. The Python verification evaluates its own complete deterministic subdivision and checks every vertex combination; it does not accept a precomputed numeric answer from the C++ program.

## Limit of this particular relaxation

The row-polygon relaxation cannot prove a threshold greater than `3/2` by the same weighted contact-triangle mechanism. Take all four depths equal to `1/2`, and the symmetric matrix

`Y=[[0,1/2,1,3/2],[1/2,0,3/2,1],[1,3/2,0,1/2],[3/2,1,1/2,0]]`.

Every row sums to three and every contact triangle equals `3/2`. The matrix belongs to the relaxed row polygons for every threshold at least `3/2`. Thus `F=3` whereas `theta*sum w_i=2 theta>3` when `theta>3/2`.

The full complementary-pair theorem gives additional information not retained in this relaxation: its two excursions on the first complementary matching are each `1/2`, producing the factor `(1+1/4)^2=25/16`. Keeping that product structure is one concrete way to go beyond the individual-pair relaxation.
