A sharp valency threshold for sandpile rank periods
Research note, 29 November 2026

sandpile_periods.pdf     Compiled paper
sandpile_periods.tex     Complete LaTeX source, including bibliography
verification/            Python 3 programs and recorded exact outputs

Theorem 1 gives the sharp 2p-step threshold and the exact rank formula.
Theorems 4 and 6 give the projective bound and the equality criterion.
Theorem 7 constructs the fixed simple cubic base graph.

Rebuild the paper with an ordinary TeX Live installation:
  pdflatex sandpile_periods.tex
  pdflatex sandpile_periods.tex

Reproduce the calculations with Python 3.8 or later:
  python3 verification/verify_periods.py
  python3 verification/check_geometry.py
  python3 verification/cubic_base.py

Export the voltage-labelled edges of the fixed cubic base for p=3, t=2:
  python3 verification/cubic_base.py 3 2 > cubic_p3_t2.json

verify_periods.py uses graph Laplacian elimination and a separate chain-length
calculation. In verification.txt, d*q-nullity is the nonnegative correction
c_n of the paper. check_geometry.py uses integral cofactors and independent
homogeneous matrix ranks. In geometry_checks.txt the signed correction
length-degree*q equals -c_n. Finite tests supplement the mathematical proofs.

Source of the voltage-tower model:
  VladimirReshetnikov/ProveIt at ef7dd0cf7be1ded73d26ec52e8b00e030a50c792
  Analysis/GeneralizedRiemannHypothesis/Article/sections/gra.tex

The archive contains a human-readable proof. It has no Lean build dependency.
