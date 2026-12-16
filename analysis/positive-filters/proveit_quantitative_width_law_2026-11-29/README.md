# A quantitative law for two-frequency zero-filter widths

* `width_law.tex` and `width_law.pdf`: the four-page theorem and proof.
* `check_profile.py` and `profile_checks.txt`: independent 75-digit checks
  of the geometric upper-edge constant and the finite-ratio comparison
  across both seams and the interior. These are numerical checks, not
  interval certificates or checks of GRH.

Rebuild with two runs of `pdflatex width_law.tex`.
Run the optional checks with `python3 check_profile.py` (`mpmath` required).

The theorem addresses the width-statistics part of Open Question 1 in
the pinned ProveIt section `Article/sections/zfg.tex`. It does not prove
GRH, optimality for nonresonant parameters, or the second-order formula
for indicator tests. No repository files or Lean proofs were modified.
