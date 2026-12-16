# Proof audit

## Main conclusion

The proved endpoint is 9*(20/31)^(1/3), approximately 7.776758455157885. The lower endpoint is 9/2.

## Geometric dependency chain

1. Existence of a minimum enclosing tetrahedron and facet-centroid contact put the original body in the position P ⊆ K ⊆ -3P, with m(K)=27|P|.
2. Grouping nonnegative mixed-area or surface-area vectors gives valid enclosing competitors. The corner and full complementary-pair inequalities follow.
3. For each coordinate omitted from a product, maximize the product of the other three shifted coordinates on the original K. The logarithmic tangent inequality supplies an enclosing tetrahedron; minimality forces that product to be at least one.
4. Four such points, their coupled diagonal deficits, and the eight directed three-cycles prove: L≤77/25 implies r³/27≥24334/15625. This is strictly larger than 31/20.
5. Therefore a counterexample must have λ=2/(L−1)<25/26. Explicit interpolation toward facet centroids supplies a uniform 1/78 lower margin, a 1/39 upper reduction, and the strengthened depth cap.
6. Two interior weights in the full complementary-pair inequality give a five-rectangle cover for each complementary pairing. Three pairings yield 125 cases.
7. The finite theorem forces one of the four admissible all-contact corners to have score at least 31/20, contradicting r³/27<31/20.

Minimum-enclosure assumptions always refer to K. The normalized body B is used to supply points inside K; its enclosure is not assumed to remain minimal.

## Finite proof

The endpoint grid encloses real intervals; it is not a restriction to rational depths. Contractions preserve all feasible real depth vectors. At fixed depths, separate affinity reduces a weighted corner sum to row vertices. Every row vertex has at least two active bounds and is represented by an outward interval description. All representatives used in polynomial comparisons are nonnegative.

Duplicate or coordinatewise larger lower representatives may be removed because every tested cycle polynomial has nonnegative coefficients. The weight candidate surviving a box must pass for every remaining row-vertex tuple; it cannot vary between tuples.

An unresolved interval, exhausted resolution, invalid case range, or incomplete traversal cannot silently count as a full proof. The final records cover all 125 cases.

## Independent checks completed

- Primary native signed-128-bit checker: all 125 cases.
- Independent native unsigned-128-bit checker: all 125 cases, split into two disjoint ranges.
- Agreement: every per-case node count, every aggregate count, and maximum depth.
- GMP arbitrary-precision arithmetic: one complete representative case, case 31, matching the native result.
- Analytic constants: exact rational Python checks.
- Latin limitation: exact arithmetic in Q(sqrt(10)), continuous Bernstein verification, and all 65 whole-arc partitions.
- Supplied reports: all three principal verifiers rerun successfully; the weighted report's independent coefficient reconstruction also passed.

The primary forest has 20,401,569 nodes, 10,195,203 proof leaves, 5,644 empty leaves, and maximum depth 30. The identity N=2(P+E)−125 holds. Both complete implementations use bounded exact arithmetic; the paper proves an overflow bound.

## Extra results and their scope

The Latin example proves a limitation of explicitly specified contact-to-vertex interpolations, complete-normal-arc groupings, and complementary-pair competitors on a relaxed contact domain. It is not a counterexample to the geometric upper bound or a new lower bound for v_*.

The pair-defect estimate from the balanced-contacts report is proved again and excludes that Latin example. It is useful additional information, but is not used to certify the main endpoint in this paper.

Exploratory numerical optimization, incomplete trial searches, and plotted samples are not proof premises. They are not included as established universal bounds.

## Source and implementation scope

The primary source supplied here includes cleaned comments, validated case ranges, and exact algebraic regrouping of the tested polynomial. These changes preserve the mathematical acceptance predicate of the complete primary run. The separately written full checker agrees with the entire primary traversal. The optional GMP mode was run only on the recorded checkpoint.

This is a computational proof with explicit mathematical reductions, not a formalization of convex geometry or the runtime in a proof assistant. Bibliographic priority beyond improvement over the supplied reports is not asserted.
