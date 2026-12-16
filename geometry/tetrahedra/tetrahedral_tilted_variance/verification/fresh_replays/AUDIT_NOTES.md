# Independent review of the inherited reflected-contact-hulls certificate

Reviewed 11 December 2026. This is a mathematical/source audit and selected replay, not a new complete 125-case calculation or proof-assistant formalization.

## Inputs and baseline

The strongest attached endpoint is the reflected-contact-hulls report:

- theta = 81753/50000 = 1.63506;
- v <= (12150000/27251)^(1/3) = 7.639494303617012726... .

The shifted-contact report uses theta = 102191/62500 = 1.635056 and gives 7.639500533363332..., very slightly weaker. The tilted report uses theta = 16307/10000 = 1.6307 and gives 7.646296812523910..., but its tilted product-support lemma is a useful independent analytic idea.

The finite certificate reused by both strongest reports has parameters

    (TN,TD,DN,DD,GN) = (327,200,16922,8192,16922)
    D0 = 8461/4096
    R0 = 35343/10000
    Rhat0 = 3705983/1048576
    tau0 = Rhat0^3/27
    C0 = 468627/1000000.

## Geometric source review

No fatal defect was found in the following arguments:

1. Minimum-enclosure existence from an inscribed ball and bounded-volume vertex bounds; facet-centroid contact from a supporting-plane perturbation; affine position P subset K subset -3P.
2. Mixed-area vector grouping and the four-normal volume formula. The edge-arc mixed-area factor is one half the edge-length times projected width, consistent with the determinant normalization |det(u_i,u_j,u_k)| = (9/2)|P|^2.
3. The corner inequality. Degenerate off-diagonal gaps are handled by a perturbation outside K only during the first mixed-volume inequality; monotonicity in K is applied after taking the limit, so containment is not incorrectly presumed for the perturbation.
4. Paired-excursion competitors. The two complementary changes act on disjoint coordinate blocks, and the weighted support budget remains <=3|K|. Negative entries of the resulting coefficient matrix are not negative mixed-area weights: the actual facet grouping uses positive geometric atoms.
5. The pair-defect bound. In each projection, the lower-left boundary chain runs counterclockwise around a convex set containing the origin; its determinants are nonnegative, and closing the chain by the endpoint chord gives the positive-defect inequality. Arbitrary contact selections are obtained by an explicitly separating perturbation and continuity.
6. Reflected-hull transfer. C_lambda = conv(P,lambda K+(1-lambda)F), F=-P/3, lies inside the previous B_lambda and K, retains the same depth contacts, and clips excursions exactly to (lambda b-(1-lambda)/3)_+. The defect comparison uses monotonicity through C_lambda subset B_lambda. The quadratic defect budget is increasing over the relevant lambda interval because lambda=D0/A and A<r-1<R-1.

## Continuous finite domain and code review

The source was read independently, concentrating on the acceptance logic.

- The 5 complementary-excursion rectangles cover the feasible pair domain; their three independent choices give 125 root cases. Relabeling depths in decreasing order is allowed because all cap cases remain covered.
- Depth contractions use outward endpoints and preserve the exact depth sum. Row polygons are enlargements, not inner approximations.
- Minimum-coordinate chambers are closed, and the four minimum-value bins overlap at endpoints. Degenerate feasible polygons still have enumerated vertices because the bounded polygon in its affine plane has enough independent active constraints.
- Exact Cramer enumeration uses denominators dividing 6, so scale 6Q represents every row vertex exactly.
- The candidate choice is outside the row-vertex-tuple loop: one fixed candidate must survive all tuples. There is no invalid exchange of existential and universal quantifiers.
- Each combined polynomial is affine in each complete row and affine in depths, permitting row-vertex evaluation and greedy affine-depth minimization. The preliminary allocation shortcut lowers the true minimum, so a nonnegative shortcut is safe.
- The pure-defect interval test retains negative raw coordinates. Its maximum product uses all four interval-corner products; it does not assume nonnegative raw N_ij.
- The pure-defect-row test uses a matching, so each participating row enters once and independent endpoint evaluation is valid.
- Node, recursion, and unresolved-interval limits return failure. They never accept incomplete branches.
- For this exact inherited tuple GN=DN, the general support-budget function is identically Rhat0. The extra general formulas therefore introduce no additional geometric assumption here, though their arithmetic is still evaluated and audited.

The source has compressed formatting and several harmless -Wmisleading-indentation warnings. These did not indicate altered control flow relative to the proof. No substantive defect was found.

## Rechecked inherited records and scalar audits

The following supplied scripts were executed successfully in this session:

    code/audit_constants.py
    code/audit_records.py
    code/audit_independent.py
    code/check_amgm_diagonal.py
    code/check_reflected_hull_transfer.py

The complete primary record audit checks all 125 distinct cases and reports:

    nodes       17,679,990
    good        11,866,343
    empty            3,586
    binary       2,525,693
    ternary        508,993
    quaternary   2,775,375
    defect       5,475,473
    maxdepth           36

It checks record hashes, exact parameter headers, successful exits, and both tree identities. This validates provenance and internal consistency of the supplied execution record. It does not re-execute the inequalities in every recorded leaf.

The supplied independent audit also passed. It validates native cases 42 and 124 and the inherited arbitrary-precision GMP case124, with the source change confined to its analytic startup authorization. The native and GMP case124 counters agree. These are selected cross-checks, not a second complete forest.

## Fresh selected executions

The source was freshly compiled with assertions enabled. Two primary cases were replayed:

- Case109: g++ -O2 -std=c++17 -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=undefined. PASS, 47,273 nodes; no sanitizer diagnostics; 29.554 seconds.
- Case124: g++ -O3 -std=c++17. PASS, 53,266 nodes; 15.864 seconds.

All traversal counters agree with the corresponding supplied logs. New logs are primary_case109_ubsan.log and primary_case124.log in this directory. The source SHA256 is 2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b.

The independent native case124 replay also passed with 49,201 nodes in 19.5993 seconds; every counter matches the supplied independent native and GMP logs. It is recorded as independent_case124.log. A fresh full forest and fresh GMP traversal were not required for the current analytic transfer; the supplied complete forest remains the finite proof dependency.

## Literature check

Primary sources consulted:

1. G. D. Chakerian, Minimum area of circumscribed polygons, Elemente der Mathematik 28 (1973), 108-111. Corollary 5 gives n^(n-1). Digitized primary OCR: https://gdz.sub.uni-goettingen.de/fulltext/PPN378850199_0028/00000115?_format=xml . DOI 10.5169/seals-29458.
2. Atsushi Kanazawa, On the minimal volume of simplices enclosing a convex body, Archiv der Mathematik 102 (2014), 489-492. Publisher abstract explicitly states the n^(n-1) bound: https://link.springer.com/article/10.1007/s00013-014-0616-6 .
3. Daniel Galicer, Mariano Merzbacher, Damian Pinasco, The minimal volume of simplices containing a convex body, Journal of Geometric Analysis 29 (2019), 717-732; arXiv:1707.03246v2. Full text https://arxiv.org/html/1707.03246v2 . The introduction states the parallelepiped ratio 9/2 and asks whether it is worst possible in dimension three. The main estimate has asymptotic nth-root ratio <=d sqrt(n), with an unspecified absolute constant; it supplies no competing explicit 3D numerical endpoint.

Targeted searches found no public primary paper establishing a stronger explicit three-dimensional endpoint than the classical 9. This is a contextual search, not an exhaustive priority claim. The report should compare its new endpoint to the strongest supplied report and avoid claiming that all external work has been excluded.
