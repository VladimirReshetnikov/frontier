WHEN THE WEAKEST CODEWORDS CHANGE SHAPE
Finite-size transitions for random code powers and alternating bilinear measurements
Research note prepared for Vladimir Reshetnikov, November 28, 2026

START HERE
  paper.pdf                 Complete paper, including proofs and references
  paper.tex                 Main LaTeX source
  sections/*.tex            Six substantive sections
  references.tex            Bibliography and pinned source links

MAIN RESULT
  For every fixed binary Schur power d>=2, the paper proves the first
  moving crossover between affine-flat minimizers and almost-balanced
  minimizers. It gives the explicit positive transition displacement and
  proves assertions about ALL minimizing functions with probability
  tending to one. The first-order distance curve and leading flat
  correction are prior results in the referenced repository and are
  explicitly credited.

  The key regular-sector theorem locates its minimum at the binomial
  extreme threshold, including the logarithmic centering, with a tight
  O_P(1) remainder. Exceptional pairs are controlled by a strict joint
  tail gain instead of deleting a large subspace of messages.

  For alternating bilinear measurements over every fixed finite field,
  the paper additionally proves two successive rate windows and a change
  from rank-two to asymptotically full-rank minimizing forms. Exact finite
  CDF bounds and the worst-case error-and-erasure implication are included.

STATUS AND SCOPE
  These are human-readable mathematical proofs, with the classical
  Reed-Muller weight gap identified as an external input. They do not
  assume RH or GRH. There is no completed Lean formalization in this
  package, and no upstream Lean rebuild was performed. Finite exact
  checks validate identities and conventions, not the asymptotic proofs.
  The source-relative novelty comparison does not certify worldwide
  publication priority. No efficient decoding algorithm or centered
  Gumbel law is claimed. See the final section of the paper for limits.

SOURCE
  Repository: https://github.com/VladimirReshetnikov/ProveIt
  Commit: ccf876bcf3fa69009e8b8b69e53ed4fd0093fb20
  Main directory: Analysis/GeneralizedRiemannHypothesis/
  Closest precursor: docs/incoming/random_schur_powers.zip
  Exact inventory and scope: evidence/source_inventory.json

BUILD
  Requires a TeX installation with latexmk, pdflatex, amsmath, amsthm,
  lmodern, microtype, geometry, booktabs, enumitem, fancyhdr, hyperref,
  cleveref, and the other standard packages listed in paper.tex.
  From this directory:

      make

  This writes paper.pdf and keeps temporary build files in build/.
  The supplied PDF figures are already sufficient for compilation.

REPRODUCE THE CHECKS
  The three exhaustive finite-enumeration scripts need Python 3.10+
  and only its standard library:

      python3 code/verify_local.py
      python3 code/verify_boolean.py
      python3 code/verify_binary_polynomials.py

  Each writes a distinct JSON file in evidence/. For the optional
  symbolic algebra, high-precision constants, and plotting dependencies:

      python3 -m pip install -r requirements.txt
      make check

  To regenerate the Monte Carlo data and all figures:

      make figures

  The simulation uses the retained seed 20261128. It minimizes exactly
  over all rank-two forms in each sampled binary design, not over all
  alternating forms. It is an illustration at small dimensions, with
  visibly slow convergence, not an asymptotic proof or an accuracy bound.

EVIDENCE
  local_exact.json                 Alternating geometry, laws, finite CDF
  boolean_exact.json               Quadratic truth tables and polar ranks
  binary_polynomial_results.json   Complete small fixed-degree census
  symbolic_checks.json             Exact expansion/channel algebra
  constants.json                   70-digit formula evaluations
  simulation.json                  Seed, dimensions, individual minima
  source_inventory.json            Pinned source paths and checksums
  novelty_review.txt               Targeted prior-art and proof comparison
  general_schur_review.txt          Independent mathematical audit
  primary_inputs.txt               Verified classical input statements
  verification_status.json         Final build and verification ledger

INTEGRITY
  SHA256SUMS lists every other file in the archive. Verify with:

      sha256sum -c SHA256SUMS

  Generated build intermediates, downloaded source archives, credentials,
  and temporary rendering files are excluded from the deliverable.
