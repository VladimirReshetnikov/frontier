# Verification record

Prepared 28 November 2026 for Vladimir Reshetnikov.

## Mathematical review

The main derivation and two separate mathematical reviews checked the following
points. These were reasoning reviews, not Lean or other proof-assistant runs.

1. The completed xi function has a nonzero positive value at the center. Pairing
   the Hadamard factors under RH gives the exact inverse-square product and the
   normalized even Taylor coefficients. Multiplicity labels are retained.
2. Riemann–von Mangoldt partial summation gives the low square-moment constant
   1/(6 pi) and high inverse-square tail constant 1/(2 pi).
3. The moving logarithms are log(a)/log(R) -> 2/3 and log(b)/log(R) -> 2.
   Keeping both is necessary for the displayed 9 pi and 1/pi normalizations.
4. The conditional Bernoulli identity is exact for the infinite population.
   Its count has finite mean for each radius and variance asymptotic to n/2.
5. The uniform Bernoulli local central limit theorem and global atom bound
   follow from an integrable Fourier majorant. They apply to the middle count
   after removing the two rare boundary blocks.
6. The entire boundary law changes by o(1) in total variation after conditioning
   on exactly n selections. The large deterministic number of low occupations
   cancels; only a tight number of holes and high occupations remains.
7. Opposite Poisson processes and all fixed extreme order statistics follow.
   Independence from bounded bulk Gaussian statistics uses exact-count Fourier
   inversion and expanding boundary truncations.
8. The bulk Gaussian theorem uses exact tilted means. The leading half-Cauchy
   means alone have a bias of order n/log(n), which is too large on the sqrt(n)
   fluctuation scale. The Catalan correction is credited to an analogous
   profile already present in the source's different additive gamma model.
9. The finite-n maximum tail expansion is independent of the n -> infinity
   limit. The infinite first moment follows from its positive log(T)/T tail.
10. The general regular-variation theorem specializes to all zeta constants.

The final manuscript was read again after incorporation of review suggestions.
The sign explanation at xi(1/2) and the extreme-order-statistic truncation
argument were clarified during review.

## Source and novelty scope

The supplied repository was inspected at commit
fc45ff3bda61ac55a2d6a098ad09df4d4d4d3d46. Exact inspected-file hashes and URLs
appear in source_manifest.json. The main RH declaration, its statement interface,
the determinant lemmas, the guide, and relevant existing article sections were
read. The full upstream Lean build was not rerun.

The new asymptotic results are ordinary mathematical proofs. No Lean source is
included that purports to formalize them. formalization_plan.md describes the
remaining work for a future formal development.

The probability theorem needs only regular counting growth; its xi Taylor
coefficient interpretation uses the supplied RH statement. Neither standard
determinant identities, rejective sampling, the saddle method, nor the general
idea of a zeta-based Fermi gas is claimed as new. Targeted primary-literature and
repository searches did not locate the precise joint opposite-edge theorem.
That is a limited novelty assessment, not proof of historical priority.

## Computational checks

- All 64 subsets of a six-element rational example passed the exact
  conditional-Bernoulli identity using fractions.Fraction. This check was rerun
  from the delivered program after packaging adjustments.
- The small-size coefficient calculation at 70 decimal digits was repeated at
  90 digits with twice as many contour nodes; maximum relative change was
  approximately 2.06e-63. Orders one and two were independently differentiated.
- Individual high-size coefficients for n = 16, 32, 64, 128 were extracted at
  their own saddle radii, then rechecked with 20 more digits and twice as many
  nodes. Relative changes were approximately 1e-70.
- The extended float64 Poisson-binomial CDF computation agrees with the
  independent high-precision positive-coefficient computation at n = 16 within
  1.9e-15 for the checked maximum events.
- At n = 16 and bulk cutoff R, five ordinates were independently regenerated
  at high precision. The stable contour expectation differs from that check by
  7.65e-13. The original coefficient-deletion calculation with rounded zeros
  is less stable, differing by about 5e-9; the extended values are used in the
  manuscript table.
- Full xi coefficients normalize all finite-cutoff events. No missing-zero
  denominator truncation is used. The event n = 128, y = 2 lies beyond the
  available table and is explicitly skipped.
- Delivered Python programs were parsed successfully. Detailed numerical
  records, data attribution, and reproducibility commands accompany the data.

The zeros have nine decimal places. The floating-point calculations are not
interval-certified, and extra working precision does not improve the accuracy
of the input zero table. None of the numerical calculations is used in the
proof of a limiting assertion.

## Artifact verification

The PDF was compiled from the delivered LaTeX source with pdfLaTeX, using repeated
passes to resolve references. All pages were rendered and visually inspected.
The final compile had no undefined references, missing characters, or overfull
boxes. The plots show exact limiting formulas and are labelled accordingly.

SHA256SUMS records the delivered files, excluding itself. The ZIP was checked
for successful decompression and for inclusion of the TeX source, compiled PDF,
numerical code, data, and provenance files.
