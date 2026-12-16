THE SHARP FOURTH-ROOT LIMIT OF SPECTRAL VARIANCE INVERSION
Research note, 29 November 2026

The note proves a sharpness theorem for the quantitative inversion problem
in ProveIt's Article/sections/flu.tex at commit
ef7dd0cf7be1ded73d26ec52e8b00e030a50c792.

Main result: an O((log(1/h))^-delta) relative variance remainder permits
only O((log T)^(-delta/4)) sharp-count accuracy in the general positive
measure class. The exponent is attained simultaneously for all stencils
with bounded node diameter and coefficient l1 norm, for 0 < delta <= 1.

The lower examples can be smooth positive densities, unit atomic measures,
or model spectra of multiplicities 1 and 2 whose ordinary count has both
Riemann-von Mangoldt main terms and an O(1) error.

At the coefficient-one boundary, nonnegative multiplicity excess instead
gives the sharp exponent delta. The implication for actual zeta zeros is
conditional on the variance remainder; that arithmetic estimate is not
proved by this note. Constructed spectra are not claimed to be zeta zeros
or zeros of any function possessing an Euler product.

Build the PDF:
  pdflatex -halt-on-error tauberian_sharpness.tex
  pdflatex -halt-on-error tauberian_sharpness.tex

Run exact checks:
  python3 check_pulse.py

The check script uses only the Python standard library and exact rational
arithmetic. It checks the finite algebra of the perturbation, while the
infinite-scale and Fourier estimates are proved in the manuscript. It
writes pulse_checks.json. No Lean formalization is claimed.

Novelty status: explicit solution of a question posed in the pinned source,
with a targeted comparison to nearby incoming reports. No certification of
global bibliographic priority is claimed. Classical Fourier Tauberian and
vanishing-moment methods are acknowledged in the manuscript.
