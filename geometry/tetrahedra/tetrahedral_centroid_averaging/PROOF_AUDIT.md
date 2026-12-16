# Independent proof audit

This audit concerns the universal bound

    9/2 <= v_* <= 60000/6821 = 8.796364169476616...

It is an analytic proof with exact finite checks, not a proof-assistant formalization.

## Starting directional argument

The original stronger attachment's normalization, opposite-enclosure mixed volumes, tilted-star support sum, finite facet motion, two directional branches, and endpoint monotonicity were independently checked. The directional estimate uses the fact that the opposite tetrahedron is supporting. No error was identified in the parts reused for the new theorem. The constants from that attachment alone can be slightly improved, but the new proof uses a additional restriction from the four nearly minimizing star enclosures.

## Uniform contact estimate used for the stars

The stars need only enclose K. Their centroid error bound does not use a supporting-facet hypothesis. For the normalized retained triples, the product is minimized at (0,theta-1,1) or (theta-2,1,1); log-concavity reduces the uniform bound to the triples (0,0,1), (0,1,1), and (1,1,1). The same finite tilt parameter is feasible in all directions. This justifies the inclusion Q_i subset K + 3 e_i (Q_i-Q_i).

## Averaging and Cauchy--Schwarz

Each unit-support-sum centroid tetrahedron R_i is centered at the origin, so its support values h_i are nonnegative. If s_i=H_i/H_* and the average of s_i is at most 1+D, then 1<=s_i<=1+4D=M. The identity

    (e_i s_i)^2 = 4(s_i-1)(s_i+1+1/s_i)/(27(1-e_i))

is exact. Bounding e_i<=E and s_i<=M gives the stated constant C. Cauchy--Schwarz is applied to the four nonnegative terms before any replacement by a worst-case error, yielding the contraction factor 1-6 C kappa sqrt(D). The squared rational comparison is legitimate because q<=1 and all sides being squared are nonnegative.

## Analytic directional constant

For the root-polytope gauge of Delta-Delta, the six root images under (I-alpha J) diag(-1,-1,1) (I+cJ) were computed independently. Their gauge values are

    49396/47875, 49396/47875, 49396/47875, 1, 211/125, 211/125.

Thus the four positive widths have pairwise ratio at most 211/125<7/4. The four-term Kantorovich inequality gives the factor 121/448. Combining it with the verified asymmetry constant 766/633 yields

    kappa^2 <= (121/448)(1399/633)^2
            = 236821321/179508672 < 4/3.

The final strict difference is 2523575/179508672.

## Shape and translation

With alpha=39/500, the integer polytope W satisfies

    A_* = H_* W / 4596.

This was checked directly from the vertices of the centered R_i. Since 0 belongs to W and eta<H_*, the rational body q eta W/4596 is contained in q A_*.

For fixed convex bodies A,B, the function t -> volume(conv(A,B+t)) is convex along every line. The proof uses fibers parallel to the translation direction: their common projected domain is fixed, their upper endpoints are suprema of affine functions of the translation parameter, and their lower endpoints are infima. Integration therefore preserves convexity. Applying the common tetrahedral symmetry group of P and W and averaging the translations puts the minimum at translation zero. The proof does not assume that the unknown body K itself is symmetric.

## Finite polytope certificate

At the final scale t=q eta/4596=31471349/22980000000, every triangular face was checked against every candidate vertex by exact rational arithmetic. Face orientations, reversed edge pairings, and Euler characteristic were checked. The hull has 46 vertices, 88 triangles, and 76 planar facets. Its volume divided by |P| is exactly

    19468938353261268786830411587 /
    6336964800000000000000000000

or approximately 3.072281284134838. This equals the polynomial

    (5019981/4)t^2 + 279710645 t^3.

The polytope W has 42 vertices, 80 boundary triangles, and 44 facets. Its exact volume is 7726099672/3. The asymmetry bound was checked on its complete set of 44 facet halfspaces.

## Final rational comparisons

For R=3.06945, b=4.6243, E=0.104791, G=0.019624,
alpha=39/500, eta=6.91678, D=0.00036, E_star=0.026,
q=0.91, and kappa^2=4/3, independent Fraction computations give:

| Comparison margin | Exact value |
| --- | --- |
| 432(1-3 alpha)-eta^3 | 59926175281/125000000000000 |
| eta(1+D)-[(1-2 alpha)b+3-9 alpha+3 alpha R] | 68463/625000000 |
| Cmax(E_star)-M^3 | 16768251783926199/121527787841796875000 |
| (1-q)^2-36 C^2 kappa^2 D | 819125889/3810166250000 |
| normalized hull volume minus R | 17941747901268786830411587/6336964800000000000000000000 |
| Cmax(E)-(R/3)^3 | 35234941396480520215225901/29876627637187304936000000000000 |
| 9(1+3E)(G+2/3-E)^2-4 | 806187167373/1000000000000000000 |
| (1/3+E-2G)b-(3E-2G)R-1 | 2483819/60000000000 |

All margins are strictly positive. Auxiliary conditions for monotonicity, positive scaling, and squaring hold.

## Limits of this audit

The exact scripts certify finite arithmetic and the finite polytopes. They do not formally verify the mixed-volume theorems or the continuous geometric lemmas. The proof establishes the stated improvement over the attached bounds; it does not resolve the cube conjecture or establish bibliographic priority.
