# The exact transport profile for a Fourier-zero deficit

- `support-finite-deficit.tex`: proof source (standard pdfLaTeX with AMS packages, geometry, and hyperref).
- `support-finite-deficit.pdf`: compiled proof.
- `check.py`: exact rational checks for the elementary numeric inequalities and the sharp linear constant. Run with `python3 check.py`; no third-party packages.
- `checks.txt`: recorded output.

The proof covers every deficit from 0 to 1/2 in the normalized setting of the ProveIt Fourier-support stability theorem. It uses the ProveIt prefix inequality, a prescribed-zero three-atom reduction, and a quantitative penalty from the second zero. It does not depend on RH or GRH.
