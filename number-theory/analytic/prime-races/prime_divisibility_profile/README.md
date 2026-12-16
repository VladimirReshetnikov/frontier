# Prime-power divisibility from extremal prime discrepancies

Research note for ProveIt, 2026-11-28.

## Contents

- `paper.tex`, `paper.pdf`: full human-readable proof of the deterministic extremal reconstruction theorem. The result uses the GRH exported from the specified Lean repository, as a mathematical hypothesis; no new Lean kernel check is claimed.
- `check_profile.py`, `numerical_checks.txt`: finite character Fourier check and numerical illustrations of the exact aligned profile using Hurwitz Stieltjes constants. The script does not compute actual extremal cutoff times or certify the GRH input.
- `source_map.tsv`: inspected repository source locations and blob IDs, and their roles in the proof.
- `formalization_plan.md`: a proposed Lean dependency/interface plan (not a compiled development).

## Reproduction

```
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
python3 check_profile.py
```

The numerical script requires Python 3.8+ and `mpmath`. A larger odd prime can be supplied as an argument, but the calculation uses quadratic-size finite character sums and may be slow. Small-q numerical illustrations are not expected to meet the asymptotic recovery threshold. The uniform approximation, growing-window theorem, and its use of simultaneous extremal prime-discrepancy cutoffs are proved in the paper, not inferred from the experiments.

## Scope and novelty

The main result is a GRH consequence: deterministic reconstruction of the prime-power quotient graph on integers up to `floor(sqrt(q)/log(q))` from a single smoothed prime-discrepancy vector at suitable arbitrarily large cutoffs. Classical prime-race covariance calculations (notably Lamzouri's Proposition 5.1, arXiv:1101.0836) already contain closely related spectral sums and arithmetic terms. The proposed contribution is the uniform least-representative approximation and the growing-window reconstruction at common recurrence times. No exhaustive priority search or fresh build of the linked Lean project was performed. No changes were made to the GitHub repository.
