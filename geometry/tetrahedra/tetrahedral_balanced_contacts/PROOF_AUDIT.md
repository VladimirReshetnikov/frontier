# Proof audit

## Certified conclusion

For every three-dimensional convex body K,

    m(K)/|K| <= 9 (7/10)^(1/3) = 7.991136015683406... < 8.

The lower endpoint remains 9/2. No statement that this endpoint is optimal, or that the exact universal constant has been determined, is made.

## Geometric obligations

1. **Minimum enclosure and centroid contact.** Compactness gives a minimum enclosing tetrahedron. Separating a missing facet centroid and tilting one facet gives a contradiction. The affine position is P subset K subset -3P, m(K)=27|P|.
2. **Opposite enclosure.** With depths a_i, the opposite supporting tetrahedron has homothety ratio L=1+sum a_i. Its volume implies L>=3.
3. **Balanced contact extraction.** With t=2/(L-1), C=(1-t)P+tK satisfies P subset C subset K and has depths summing to exactly 2. The minimum-enclosure identity continues to refer to the ORIGINAL K. No claim that -3P minimizes volume around C is used.
4. **Mixed-area competitor.** Partitioned nonnegative mixed-area measures have zero-sum vector integrals. Support subadditivity and mixed-volume monotonicity bound their support budget by 3|K|. The four-normal volume formula produces the corner inequality r^3>=27T.
5. **Single-contact upper caps.** For each positive xi_ij, another offdiagonal xi_ik is nonnegative because the other two sum to 1+a_i-xi_ij>=a_i. Cyclic vertex choices give T=(1+a_i)xi_ij. Under a proposed counterexample, xi_ij<=tau/(1+a_i) and (1+a_i)^2<=3tau.
6. **Pair-excursion lower caps.** The newest supplied report's five-point facet grouping gives r^3>=27(1+b_ij(K)). Its proof is reproduced. Since balanced c_i still lies in K, a_i-xi_ij<=b_ij(K), hence xi_ij>=a_i-(tau-1) under the counterexample. This does not equate original and auxiliary depths.
7. **Row bounds.** Y_ii=0 and Y_ij=xi_ij+a_j have row sums 3, nonnegative lower bounds max(0,a_i+a_j-tau+1), and upper bounds a_j+min(1,tau/(1+a_i)).
8. **Row-vertex reduction.** F=tr(Y^3)/3 is affine in each row separately. Its minimum on the product of four nonempty compact row polytopes occurs at a vertex tuple. At most one of the three coordinates in a row vertex is not at a lower or upper bound, so the enumerated patterns cover every vertex, including degeneracies.
9. **Contradiction.** The exact finite theorem F>=4tau at tau = 10/7 gives a corner T>=tau and contradicts r^3<27tau. Thus the unrounded cube-root endpoint follows directly. Its cube 5103/10 is less than 512.

## Exact finite obligations

- The root cap is checked by integer squares and contains every depth with (1+a_i)^2<=3tau.
- Positivity, sorting and sum constraints are propagated with outward rounding.
- Every real feasible depth, not only grid points, survives all contractions.
- Lower and upper coordinate-bound intervals are rounded outward. Negative products are not needed in the main cycle check: every factor is nonnegative.
- Row-vertex patterns are discarded only when their residual interval cannot meet its required lower/upper bounds throughout the box.
- If no row patterns remain, the associated feasible row polytope is empty, so the matrix assertion is vacuous. A nonempty compact row polytope must have a vertex, and all actual vertices are represented.
- All eight oriented-cycle product lower bounds are summed and compared with 4tau by integer cross multiplication.
- Every binary split covers its entire parent, with a shared boundary. The tree is complete; bad tokens, invalid splits, truncated input, and unused bytes are rejected.
- The checker pins the two delivered thresholds and scale, and rejects Python optimization modes.

## Completed main certificate

- Threshold: 10/7; scale: 2^26.
- Root cap numerator: 71,819,684.
- Good leaves: 28,711; empty leaves: 50; internal nodes: 28,760.
- Total nodes: 57,521; maximum depth: 28.
- SHA-256: 609da68867c3324fcb32f18277170b91e65e3a3b2c2864c069e17008195fd716.
- Successful independent integer replay is recorded in verification.txt.

The geometric reduction and checker source were independently reviewed. The generator is not trusted by the checker. This is a computer-assisted proof, not a proof-assistant formalization.

## Additional results, not premises of the main theorem

- The pairwise contact-defect theorem gives |K|/|P|>=L+sum(a_i a_j-xi_ij xi_ji)_+. Its proof uses an exact projection-chain mixed-volume identity and a perturbation/continuity argument for degenerate contacts.
- The exact regular-tetrahedral sphere-partition determinant is sqrt(2)*acos(-1/3)^3, not pi^2. The calculation concerns that partition; it does not prove optimality over all partitions.
- Random numerical checks of the projection-chain formula are diagnostics only.

## Supplied reports

All three supplied exact verification programs were rerun successfully. Their numerical conjectures were not used as theorems. The main proof needs only the corner inequality of the mixed-area report and the individual pair construction of the paired-excursion report, both restated and proved in the paper. It does not require the older large certificate, star-minorant constants, or any assumed sharp sphere-partition value.
