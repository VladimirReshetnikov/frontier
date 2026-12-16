# Adversarial final review

Reviewed the complete file
`sharp_torsion_selection.tex` (relative to the archive root) on 29 November 2026.
No edits were made to the manuscript by this reviewer.

## Verdict

The mathematical argument is correct. No unresolved mathematical gap was found
in the main upper bound, lower construction, uniform phase theorem, exact
large-tolerance plateau, unequal-tolerance product theorem, power-series
extension, multivariable extension, or Lubin--Tate extension.

The decisive steps were rechecked independently:

* simultaneous weighted residue-tree bounds at every depth, including repeated
  marks and the degenerate first shell at p=2;
* exclusion of marked leaves via the strict bound A<1/Dmax;
* conversion from weighted excess to the sum of positive losses;
* the two saving bounds S>=alpha W and S>=W-c;
* convexity, C1 matching, logarithmic concavity and slope bounds for the
  piecewise potential;
* every induction boundary, including h=1, h0>1 and h<=delta+1;
* the floor-plus-one distinction between blocking and guaranteed success;
* the explicit late-block constants and their uniformity in the prime;
* both cases of the delta>=1 phase law, including n=1;
* the exact integer capacity U_h(e_h-1)=h-1-1/(p-1)+r_h;
* memberwise preservation of losses and budgets under root reduction;
* normalized unequal losses and their product potential;
* truncation of integral formal series at a fixed finite endpoint;
* subadditive accumulation of positive Gauss increments in several variables;
* replacing the cyclotomic branching integer p by the Lubin--Tate residue
  cardinality q, with the normalization v(pi)=1.

## Required small correction

In the proof of the phase theorem, the line

    (1+B/delta)^(n-1) < (1+16n)^(n-1)

is not literally true when n=1, since both sides then equal one. Replace the
strict inequality by a weak inequality. This does not change the theorem,
constants, or argument.

## Optional clarity improvements

1. Start the plateau upper-bound proof with an explicit assumed blocker through
   Hstar before invoking the root-reduction lemma, which is stated for blockers.
   The actual root-reduction operations work for every packet, so the omission
   is not a mathematical gap.
2. After the product-budget sharpness example for a common tolerance, say that
   unequal fixed tolerances follow by performing the construction with their
   maximum. This directly supports the preceding general sharpness sentence.

## Source and scope checks

The cited repository question `cost:q:cardinality`, including part (b), the
Lubin--Tate metric label `cost:lem:metric`, and the cited Lean theorem names are
present in the pinned source. The source tree contains 87 incoming ZIP archives,
and the extracted inventory contains 747 text files, as the manuscript says.

The novelty claim is appropriately limited to the stated source question and a
targeted comparison. The manuscript does not claim an independently established
publication-priority result, a new Lean proof, or a new arithmetic conductor
improvement. It explicitly distinguishes the order exponent H from the torsion
order p^H, and leaves the leading constant and small-tolerance transition open.

The finite checks and the two reviews are correctly described as within-session
verification, not external peer review or kernel checking.

## Correction status

The required small correction has been applied in the current manuscript:
`(1+B/\delta)^{n-1}\le(1+16n)^{n-1}` now uses a weak inequality.
This was checked against the actual LaTeX source when preparing the archive.
It resolves the stated `n=1` boundary issue without changing the theorem or constants.
