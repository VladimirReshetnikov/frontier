PROVEIT RESEARCH EXTENSIONS
Research prepared with ChatGPT, November 29, 2026

This archive contains two mathematical papers with full proofs, editable
LaTeX sources, compiled PDFs, and reproducible verification artifacts.

START HERE

1. fibonacci_detectors/paper.pdf
   Fibonacci bounds for zero multiplicities in detecting subfields.

   The repository's multiplicity coefficient 5^r is improved to F_(3r+2),
   with the same subgroup H=C_3^r and the same detecting subfield.
   The new positive integral character identity gives a uniform proof.
   Examples: 25 -> 21, 125 -> 89, 625 -> 377.
   The optional extra C_2 factor changes 3*5^r to 3*F_(3r+2).

2. spectral_conditioning/paper.pdf
   Sharp gamma approximation thresholds for conditioned spectral sums.

   Generalized-gamma weights produce a continuum of thresholds; for
   reciprocal-square zeta-type spectra, the count exponent is 4r/(4r+1).
   The paper proves the exact total-variation transition and the optimum
   over all positive coordinate gamma rates with fixed shape.
   A bounded-beta endpoint gives a Gumbel transition at n/sqrt(log n).

Each subdirectory contains its paper.tex, complete proof, code, data, and
instructions. Source references are pinned to repository commit
a385421fbe12f2b79297ad0fd97522313ce7b692.

WHAT THE RESULTS ESTABLISH

The arithmetic paper strengthens the multiplicity estimate in
nab:thm:lowdegree and addresses the optimization question nab:q:lowdegree.
It preserves the existing detector degree and zero-set equivalence.
It does not establish the globally optimal multiplicity coefficient.

The probability paper extends ana:thm:block and ana:cor:fourfifths.
The additional minimax theorem distinguishes the exact gamma case r=1
from every fixed r != 1 in the generalized-gamma family.
Its assumptions and all limiting constants are stated explicitly.

These are proved extensions of the inspected baseline. The bounded
literature check does not certify worldwide priority or a major-breakthrough
designation. The results do not depend on accepting the repository's RH
proof and do not themselves prove RH for a new number field.

REPRODUCE

The arithmetic checks use only the Python standard library:

    cd fibonacci_detectors
    python3 code/verify.py
    pdflatex -interaction=nonstopmode -halt-on-error paper.tex
    pdflatex -interaction=nonstopmode -halt-on-error paper.tex

The probability checks need the packages in requirements.txt:

    cd spectral_conditioning
    python3 code/verify_and_plot.py
    latexmk -pdf -interaction=nonstopmode -halt-on-error paper.tex

Run each group from the corresponding subdirectory.
The supplied PDFs are ready to read without rebuilding.

VERIFICATION RECORD

REVIEW_NOTES.txt describes the proof checks and their limits.
provenance.json records inspected sources and their identifiers.
Each paper's data/verification.json records its executed computations.
MANIFEST.sha256 records a SHA-256 digest for every other delivered file.

The new theorems have complete written proofs and internal AI-assisted
cross-checks. They have not been formally verified in Lean or externally
peer reviewed. Computations support the finite identities and examples;
the proofs for all parameters do not rest on finite tests.
