# Factorization Methods in Combinatorial Coefficient Calculus

**Real stability, prime-adic edge residues, and optimal inverse-series bounds**

Research continuation prepared for Vladimir Reshetnikov, December 14, 2026.

## Contents

- `coefficient_refinements.pdf`: complete paper with proofs, examples, two figures, and references.
- `coefficient_refinements.tex`: complete LaTeX source; the two included PDF figures are its only external document inputs.
- `figures/`: vector PDF figures and PNG previews.
- `scripts/`: four independent verification programs and the figure generator.
- `verification/`: JSON records from the completed checks.
- `SOURCE_PROVENANCE.md`: exact reviewed source revision, relevant source labels, and attribution notes.
- `SHA256SUMS.txt`: hashes of the archive's substantive files.

## Main results

1. An exact real-stability classification for coefficients of separable multitype implicit systems: scalar real-rootedness together with positive balance on every strongly connected component. The paper also proves sharp positivity thresholds, exact support criteria, and a decomposition into a random forest root set plus independent scalar contributions. Mixed dependence between different types is independent of the scalar profiles.
2. An elementary lower valuation polygon and a complete first-residue formula on every edge for unsigned Stirling numbers of the first kind. Consequences include digit criteria, a contact-count recursion, prime-power row formulas, and stronger eventual-divisibility certificates. For example, the exact eventual threshold for divisibility of c(n,5) by 1024 is n=25.
3. An exact optimization theorem for the smallest inverse Taylor radius allowed by a compact convex coefficient budget. A polytope admits an extremizer using at most two vertices. The paper gives three explicit finite total-budget phases, sharp infinite ell-p formulas with attained endpoints, an optimal weighted inverse norm and a certified tail bound, and a rank-one Hessian for the radius.
4. A complete classical repair of the monograph's normalized Bell log-concavity proof, with the sharp positive Touchard parameter range.

The source review and the literature attribution are explicit. Classical Abel determinants, matrix stability theory, Newton-polygon methods, positive majorants, and the Bell inequality are not claimed as new discoveries. The completed extensions improve and develop the reviewed monograph; exhaustive worldwide priority is not asserted. No Lean verification is claimed.

## Build the paper

From this directory, either:

```bash
tectonic coefficient_refinements.tex
```

or, with a standard LaTeX distribution containing the packages in the preamble:

```bash
latexmk -pdf coefficient_refinements.tex
```

No bibliography download is required. The bibliography is included directly in the TEX source. Keep the `figures` directory beside the TEX file. Tectonic was used for the delivered PDF.

## Reproduce the exact checks

Python 3.10 or later is recommended. The exact checks use only the standard library. Run without `-O`, since assertions implement the comparisons.

```bash
python scripts/verify_coefficient_factorization.py > verification/coefficient_checks.json
python scripts/verify_stirling_edges.py > verification/stirling_checks.json
python scripts/check_reversion.py > verification/reversion_checks.json
python scripts/verify_bell_repair.py > verification/bell_checks.json
```

The completed runs cover:

| Program | Checks |
|---|---|
| Coefficient factorization | 105 direct fixed-point comparisons, including 28 forced degenerate profiles; 48 forest enumerations; the mixed-profile example |
| Stirling edges | 161,910 edge residues; 1,250 row contact counts; 960 prime-power coefficient checks; rows through 250 and primes 2, 3, 5, 7, 11 |
| Reversion | 56 recursive coefficient comparisons; 52 geometric-majorant coefficients; 200 finite-budget cases; 21 infinite ell-1 extremizers; exact rational ell-2 and Hessian examples |
| Bell repair | 55 exact recurrence-identity checks at five positive rational parameters |

If installed, `mpmath` produces the reversion script's supplementary 80-digit numerical table; otherwise that table is explicitly skipped. The decimal values are illustrative and are not rigorous interval certificates. The mathematical claims rely on the paper's proofs, not on finite checks.

## Reproduce the figures

The generator requires `numpy` and `matplotlib`:

```bash
python scripts/make_figures.py
```

The Stirling plot uses exact integers before plotting. The inverse-budget plot evaluates proved explicit formulas. Neither figure uses fitted data.
