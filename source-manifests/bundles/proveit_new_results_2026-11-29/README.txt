THREE EXACT RESULTS DEVELOPED FROM PROVEIT
29 November 2026

START HERE
  research_results.pdf       Combined reading copy: overview and all three papers
  research_overview.pdf      Three-page guide to results, scope, and dependencies
  research_overview.tex      Editable LaTeX source of that guide

PAPERS
  abelian_saturation/
    abelian_saturation.tex and abelian_saturation.pdf
    check_exact_histograms.py and exact_histogram_results.json

    Exact minimum Euler-factor disagreement density for every nontrivial
    finite abelian character group, first attaining degree, all equality
    cases, first gap in attaining canceled degrees, and a degree-independent
    distinguishing-prime bound using the repository's Dirichlet-GRH input.

  tauberian_sharpness/
    tauberian_sharpness.tex and tauberian_sharpness.pdf
    check_pulse.py and pulse_checks.json

    Optimal fourth-root logarithmic inversion rate in the positive-measure
    class, including simultaneous bounded stencil families, unit atoms,
    artificial multiplicity-one-and-two spectra with both ordinary counting
    terms and O(1) error, the sharper coefficient-one endpoint, and an
    all-scale deterministic-noise lower bound.

  symplectic_trichotomy/
    symplectic_trichotomy.tex and symplectic_trichotomy.pdf
    verify_trichotomy.py and verification.json

    Growing-field detection limits for symplectic pairings on cactus graphs:
    odd-cycle forbidden-pattern limits, square Poisson limits, longer-even
    Gaussian limits, the higher-dimensional contrast, and mixed profiles.

STATUS AND SCOPE
The papers contain complete mathematical arguments and separate the inherited
inputs from the new claims. The first solves the saturated portion of an
explicit repository question; it does not give the entire smaller-degree
profile. The second resolves the stated general positive-measure rate
question. Its artificial spectra are not asserted to be zeta zeros.
The third is an unconditional asymptotic extension of exact cycle laws.

Novelty is assessed relative to the pinned repository, selected nearby reports,
and a targeted primary-source literature comparison. Global bibliographic
priority or the status of a major named breakthrough has not been established.
These new papers are not Lean-formalized and have not undergone external peer
review. Exact programs check finite identities and examples; the analytic and
structural proofs are in the manuscripts.

SOURCE PIN
  Repository: VladimirReshetnikov/ProveIt
  Commit: ef7dd0cf7be1ded73d26ec52e8b00e030a50c792
  Base path: Analysis/GeneralizedRiemannHypothesis/
  Main inputs: Article/sections/eul.tex, flu.tex, cmp.tex

provenance/source_manifest.json records verified Git blob identities and
SHA-256 hashes for the 34 retrieved current-article files.
provenance/tauberian_comparison_manifest.json records the selected incoming
archive comparison, including a failed retrieval that was not inspected.
REVIEW_AND_SCOPE.txt gives a detailed account of proof review and limits.
checksums.sha256 records the delivered files' hashes, except its own hash.

REBUILD THE PDFS
Use Python 3.10+ and a TeX installation with pdflatex and the standard packages
used in the source files (amsmath, amssymb, amsthm, mathtools, lmodern,
geometry, hyperref, fancyhdr, microtype, booktabs, array, tabularx, enumitem).

From this directory:
  python3 -m pip install -r requirements.txt
  python3 reproduce.py --pdfs

The script compiles every source twice and merges the results with bookmarks.
You can compile any paper independently by running pdflatex twice in its
subdirectory. The combined PDF requires pypdf; individual PDFs do not.

RERUN THE FINITE CHECKS
  python3 reproduce.py --checks

This runs all exact checks and retains an exact-only symplectic result in
verification_exact_rerun.json without overwriting the delivered diagnostics.
The Euler enumeration requires NumPy. The pulse checker and exact cycle
checker use only Python's standard library. Do not run Python with -O:
the verification programs use assertions.

OPTIONAL SEEDED MONTE CARLO DIAGNOSTICS
  python3 reproduce.py --diagnostics

The diagnostics require NumPy. Their sampling errors are recorded; they are
illustrations, not proofs. Outputs can vary slightly with numerical-library
versions. All finite identities are checked with integer/rational arithmetic.

The delivered environment used Python 3.12.14, NumPy 2.3.5, pypdf 6.21.4,
and pdfTeX 1.40.27 (TeX Live 2025 development build). No external network
access is needed to build the sources or run the checks after dependencies
are installed. Rebuilding can change PDF byte hashes through metadata.

No remote repository changes, publications, or messages were made.
