DIRICHLET CHARACTERS FROM SPARSE MAGNITUDE SAMPLES
Research note prepared for Vladimir Reshetnikov
28 November 2026

START HERE
  dirichlet_magnitude_recovery.pdf -- complete 14-page paper
  dirichlet_magnitude_recovery.tex -- main LaTeX source
  sections/*.tex                  -- complete included proof sections

MAIN RESULT
For every real nonconstant polynomial P and every sigma>1, the labelled
samples |L(sigma+i P(j), chi)|, j>=1, uniquely determine a primitive
Dirichlet character chi, including its conductor.

The result extends to finite products and quotients with integer
primitive-character multiplicities, finite unknown Euler-factor
deletions, unknown positive calibration, density-zero sample erasures,
and vanishing mean absolute logarithmic errors.

The arithmetic mechanism confines all potentially interfering
prime-logarithm frequencies to at most two primes. Weyl cancellation
recovers every other local coefficient; primes in residue classes and
character orthogonality recover the primitive packet.

QUANTITATIVE RESULT
A displayed Gaussian decoder recovers all Euler parameters a_p for
p<=P from at most 32 P (log R)^2/pi + 3 magnitude readings, where
R=ceil(64 P^2/eta). Every numerical constant is proved in the paper.

With eta=1/4, raw magnitude errors <=1/(256 P^2) give complex prime
coefficient error <1/8. Using the supplied Dirichlet GRH theorem and
Jao--Miller--Venkatesan's prime-character estimate, for every B>2 and
sufficiently large Q this identifies an unknown primitive character
of conductor <=Q using O_B((log Q)^B (log log Q)^2) readings.

The polynomial theorem and analytic finite decoder are unconditional.
Only the polylogarithmic conductor bound invokes Dirichlet GRH.
The large-Q threshold is not made numerical. The result bounds
measurements, not the runtime of exhaustive candidate enumeration.

VERIFICATION STATUS
The paper contains complete mathematical proofs.
Separate mathematical derivation reviews were conducted within this
research session. This is not external peer review.
The new theorems have NOT been formalized or compiled in Lean.
The supplied GRH source was inspected, not rebuilt or kernel-replayed.
The source snapshot is:
9a54e11912c222071b9cc79e8ea56008b6720613

All 32 merged Article sections were searched for overlap. Selected
nearby primary literature was checked. No matching theorem was found;
the review does not establish exhaustive publication priority.
The manifest states the additional limits of the repository survey.

CONTENTS
  sections/polynomial_rigidity.tex  -- resonance, extraction, packet,
                                      stability and energy proofs
  sections/finite_decoder.tex      -- explicit Gaussian decoder and GRH
                                      consequence at a known modulus
  sections/bounded_conductor.tex   -- unknown conductor bounded by Q
  sections/examples_and_scope.tex  -- sharpness, numerical results,
                                      formalization plan and limitations
  scripts/polynomial_demo.py       -- exact finite checks, sparse
                                      sampling experiment and figure
  scripts/finite_decoder_check.py  -- constant checks and noisy decoder
  scripts/verify_manifest.py       -- archive file-integrity checker
  results/*.json                  -- recorded checks, error budgets
  results/finite_decoder_samples.csv -- 6,351 positive magnitude readings
  figures/*                       -- paper figure in PDF and PNG
  provenance/source_manifest.json -- pinned repository paths/blob hashes
  provenance/novelty_review.txt    -- comparison with prior results
  provenance/mathematical_review.txt -- review scope and key checks
  SHA256SUMS                      -- integrity hashes for all other files

REPRODUCTION
Use Python 3.10 or later and the packages in requirements.txt.
From this directory:
  python3 scripts/polynomial_demo.py
  python3 scripts/finite_decoder_check.py

The first numerical experiment intentionally exhibits slow,
nonmonotone convergence. It does not certify a finite-N Weyl error.
The finite Gaussian experiment does have the paper's explicit
analytic error allowance, with floating computations labelled as such.
The CSV's demonstration noise is bounded in LOG magnitude; it is not
claimed to use the separate raw additive-noise budget.

To rebuild the paper with a standard TeX Live installation:
  latexmk -pdf -interaction=nonstopmode -halt-on-error dirichlet_magnitude_recovery.tex
Alternatively run pdflatex twice. Required packages are standard
LaTeX packages including mathpazo, lmodern, amsmath, mathtools,
microtype, geometry, enumitem, fancyhdr, hyperref and xurl.
Keep the sections and figures directories alongside the main source.

To verify the delivered files before rerunning scripts:
  python3 scripts/verify_manifest.py

Rerunning experiments changes generated JSON/CSV/figure files and may
therefore change their hashes; the SHA256SUMS file authenticates the
delivered versions, not a newly reproduced build.

