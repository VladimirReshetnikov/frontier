SHARP GAMMA APPROXIMATION THRESHOLDS FOR CONDITIONED SPECTRAL SUMS
Research prepared with ChatGPT, November 29, 2026

MAIN RESULTS

For generalized-gamma weights with density proportional to
g^(theta-1) exp(-b g^r), the paper proves the exact total-variation transition
for low spectral coordinates conditioned on a small positive weighted sum.
It also solves the asymptotic minimization over every deterministic positive
gamma rate vector, with shape theta fixed.

For a zeta-type spectrum and reciprocal-square weights, the critical count
exponent is 4r/(4r+1). The ordinary gamma case r=1 recovers the repository's
four-fifths result. For r != 1, fitting the rates reduces the transition
constant but cannot remove the gamma approximation threshold.

For bounded Beta(theta,1) weights, a separate theorem proves a Gumbel
transition at block size n/sqrt(log n), under the stronger classical
zero-counting remainder stated in the paper.

Exact tilted independent coordinates remain valid on the larger range h=o(u).
The reported thresholds concern approximation within the gamma family.

FILES

paper.tex                 Main LaTeX source.
paper.pdf                 Compiled complete paper.
sections/                 Full proofs, scale calculations, discussion, sources.
code/verify_and_plot.py    Reproducible algebra, quadrature, and Monte Carlo.
data/                     CSV results, verification metadata, source provenance.
figures/                  PDF and PNG figures used in the paper.

REPRODUCTION

From this directory:

    python3 code/verify_and_plot.py
    latexmk -pdf -interaction=nonstopmode -halt-on-error paper.tex

Python packages: numpy, scipy, sympy, matplotlib.
Exact versions from the executed checks are recorded in data/verification.json.
The PDF uses ordinary packages available in a standard TeX Live or MiKTeX
installation. It can also be compiled by running pdflatex repeatedly until
cross-references stabilize.

VERIFICATION AND SCOPE

The numerical code checks gamma moments and spectral constants, compares
the exact normalizer with quadrature, and produces 48 finite-product
Monte Carlo estimates using 6,000 samples each and seed 20261129.
The experiments use deterministic triangular arrays. They do not sample
actual zeta zeros or the rare conditional event, and do not verify the
asymptotic proof. Monte Carlo errors do not bound finite-size bias.

The complete probability proofs are in the source and PDF. No Lean
formalization or external peer review is claimed. The novelty comparison
is bounded by the inspected repository revision and the targeted literature
search described in the paper. No new RH proof is asserted.
