# Verification record

## Mathematical review

The papers were developed in separate assistant workstreams. A third workstream independently reviewed the matrix proof's relation-counting and cluster arguments and the analytic proof's uniqueness, counterexample construction, and sharper leading constant. The lead workstream then read the complete manuscripts and checked the central statements against the pinned repository. Detailed review notes are in `provenance/`.

These were assistant proof reviews, not external peer review or formal verification. No fatal gap was found in the final arguments. The package supplies the arguments themselves so that a reader can assess the claims independently.

The matrix review specifically checked the characteristic-two all-ones exception, exact common-kernel strata, uniform conditional Gram bounds, the passage from witness counts to rare-event indicators, and the aggregate contribution of clustered tuples to all factorial moments. The final text makes clear that row-agreement conditions are imposed on the remaining random rows and that discarding bad-row constraints is used only for an upper bound.

The analytic review checked principal branches, the additive constant controlling the origin in the inward maps, the adverse term in the boundary expansion, the strict contour-shift constants, positive envelopes, finite moment matching, and the primitive-character restriction. The sharper constant is established only in the two strict regimes; the equality case is explicitly left open.

## Exact finite algebra

`orthogonal_poisson/verify.py` ran successfully, using only exact integer and rational arithmetic for its finite assertions. The separate displayed constants use 60-digit Decimal arithmetic with an elementary bound on the omitted infinite-product tail.

| Check | Cases in the recorded run |
| --- | ---: |
| Binary orthogonal matrices of size 6, fully enumerated | 23,040 |
| Principal blocks across all matrices of sizes 1 through 6 | 1,498,426 |
| Projection-defect formula and complement identities | 1,072 |
| Projection-product subadditivity | 17,152 |
| Separation-entropy inequalities | 25,600 |
| Exact row and three-row relation counts | 4,556 |
| Quadratic Gauss-sum checks | 4,382 |
| Exact Gram/Fourier-inversion coordinates | 344 |

All assertions passed. No random simulation was used. Full group orders, histograms, finite counts, and limiting constants are in `orthogonal_poisson/verification_results.json`.

These computations check finite identities and normalizations. They do not establish the Poisson limit or a usable rate of convergence for small matrices. Those assertions depend on the mathematical estimates in the paper.

## Analytic construction checks

`prime_sampling/checks/prime_sampling_checks.py` ran successfully with mpmath 1.3.0 at 90 decimal digits, together with exact rational arithmetic for finite-product assertions.

| Check | Cases in the recorded run |
| --- | ---: |
| Total assertions | 2,618 |
| First inward-map grid points | 624 |
| Second inward-map grid points | 156 |
| Positive-real preimage checks | 30 |
| Designated exact positive/negative zeros of the finite product | 142 |
| Finite-tail comparisons | 72 |
| Failures | 0 |

The companion README proves an elementary bound for the entire omitted tail of the prime-power product and distinguishes that bound from the numerical illustrations. Finite grids do not prove selfmap statements globally or establish asymptotic limits. No numerical inversion of the infinite annihilator is claimed. The manuscript contains the analytic proofs.

## Documents

The final matrix PDF has 14 pages; the Fourier-sampling PDF has 13 pages. Both were compiled with pdfTeX/LaTeX and checked after cross-references stabilized. Their final logs contain no unresolved references, overfull boxes, underfull boxes, or LaTeX/package warnings.

All 27 pages were rasterized with Poppler and inspected in contact sheets. Dense proof pages and the comparison table were additionally inspected at readable resolution. No clipping, overlapping equations, or unreadable references were observed. Each paper's `document_qa.json` records its page count, visual-review scope, and final hashes.

The archive includes sources and a normal TeX Live build script. Temporary compilation auxiliaries, rendering images, and the environment-specific TeX format/font-map workaround are excluded from the research package.

## Dependency and priority limits

Both main results are unconditional. Only the application to mixtures of real Dirichlet zero-ordinate measures assumes the repository's Dirichlet GRH input. The source repository's Lean proof was not independently rebuilt, and neither new theorem has a Lean formalization in this package.

The exact source snapshot and inspected inventory are recorded in `SOURCE_MAP.md` and `provenance/source_inventory.json`. The focused external search found no exact prior statement or verified theorem directly subsuming the new conclusions, but weighted-completeness literature remains a meaningful area for specialist priority review. No global publication-priority certification is claimed.
