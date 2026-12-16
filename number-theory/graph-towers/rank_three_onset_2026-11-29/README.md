# Rank-three graph towers: sharp onset threshold

This research packet resolves the rank-three case of open question 2 in `Analysis/GeneralizedRiemannHypothesis/Article/sections/gra.tex` of ProveIt. The minimum loop count for unbounded onset is `max(4,p)`. The proof constructs two towers agreeing through level `k` and computes their exact valuation difference at level `k+1`.

## Contents

- `rank_three_onset.tex`, `rank_three_onset.pdf`: complete human-readable proof and discussion (9 pages).
- `verify.py`: independent exact cyclotomic-coordinate computation; uses Python 3 standard library only.
- `verification.txt`: captured successful output for 11 test cases.
- `SHA256SUMS`: integrity hashes for the four substantive files and this README.

## Reproduce

Run `python3 verify.py` to repeat the finite checks. To rebuild the article, run `pdflatex -interaction=nonstopmode -halt-on-error rank_three_onset.tex` three times (standard TeX Live packages). The finite tests are not a premise of the general proof.

## Dependencies and scope

The unbounded-onset proof uses the published eventual-polynomial theorem of DuBose and Vallières (DOI 10.5802/alco.304). The sharp threshold and the exact disagreement formulas do not require GRH. The logarithmic upper bound is taken from the repository's quantitative onset theorem `gra:thm:onsetrank`, not re-proved here.

The inspected source was `gra.tex`, blob `3eada5eb1cc95b2590223a4d9d223699d65765a4`, main head `68138804e46e43056c84fcf431a7e93e175ee3dd`. See the manuscript for the precise comparison with the repository and literature. This is a solution for rank three, allowing multigraphs; higher ranks and simple graphs remain open here. The manuscript is not Lean-formalized. Novelty is relative to the inspected source and targeted search, not an exhaustive priority claim. No repository files were modified.
