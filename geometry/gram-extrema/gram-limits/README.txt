# Algebraic phase structure for integral Gram determinants

This packet contains a self-contained research note extending the integral-Gram problem in ProveIt's Generalized Riemann Hypothesis article. The new theorems are unconditional and do not use RH or GRH.

## Main result

For a rank-two integer matrix with n columns and exactly z zero two-column minors, minimize

    E(A) = det(A Aᵀ) / gcd(all two-column minors)².

When z/n² tends to any c strictly between 0 and 1/2, the minimum divided by n² tends to H(2c). The paper proves:

- existence of this limit for every such c, including exact zero counts;
- a finite optimization over an explicitly bounded set of primitive directions;
- a uniform O(n^(3/2)) finite-size error on every compact density interval;
- locally Lipschitz dependence and finitely many algebraic branches on each compact interval;
- algebraic degree at most six for each branch, and at most six for the limiting value at every rational density.

The finite reduction is effective but deliberately enormous. It is not claimed to be an efficient algorithm, and the packet does not compute all low-density branches. It extends the previously delivered explicit phases for c ≥ 5/36.

## Files

- `paper.tex`, `paper.pdf`: complete argument and references (11 pages).
- `code/verify.py`: exact arithmetic checks, including the sextic resolvent identity and three complete integer-matrix construction witnesses.
- `checks/verification.json`: reproducible check results.
- `checks/exact_witness_*.csv`: compact matrices, recorded as primitive direction/multiplicity pairs.
- `checks/pdf_verification.json`, `checks/latex_build.log`: document verification and compilation record.
- `provenance.json`: pinned repository commit and verified source hashes.
- `requirements.txt`, `Makefile`: reproduction aids.

## Reproduction

With Python 3.10+ and the version of SymPy in `requirements.txt`:

    python3 code/verify.py

With a standard LaTeX installation including `latexmk`, Latin Modern, AMS packages, `mathtools`, `microtype`, `enumitem`, and `hyperref`:

    make paper.pdf

The finite support theorem and the correctness proof of real quantifier elimination are mathematical arguments, not results of a large numerical search. The general quantifier-elimination instance was not run.

## Verification status

The exact checks pass. The paper was compiled and visually inspected. An independent assistant review examined zero-mass elimination, the finite support proof, exact-count correction, and the degree-six argument. No Lean formalization or full rebuild of the repository's RH/GRH proof is claimed.

The result is a new extension relative to the inspected repository and earlier delivered phase report. No absolute literature-priority claim or resolution of a prominent classical conjecture is made.
