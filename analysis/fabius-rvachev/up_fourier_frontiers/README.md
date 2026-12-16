# Rare Fourier valleys and fractional derivative spectra of Rvachev functions

Research continuation of the Fourier-decay manuscript in ProveIt, with the supplied Fabius endpoint, exact-values and inverse papers as related context.

## Contents

- `up_fourier_frontiers.tex`: self-contained LaTeX source, including bibliography.
- `up_fourier_frontiers.pdf`: compiled, 19-page manuscript.
- `check.py`, `check.txt`: exact rational checks of binary finite autocorrelations, followed by numerical evaluation of the periodic profile and parity correction.
- `general_check.py`, `general_check.txt`: numerical profiles in bases 3 and 4.
- `requirements.txt`: dependency for the numerical scripts.

## Build

Run three passes of `pdflatex -interaction=nonstopmode -halt-on-error up_fourier_frontiers.tex`, or use `latexmk -pdf up_fourier_frontiers.tex`. Standard LaTeX packages are listed in the preamble. No code execution or external assets are required for the document build.

## Reproduce computations

Use Python 3.10+ and install NumPy, then run (with assertions enabled):

```
python -m pip install -r requirements.txt
python check.py
python general_check.py
```

The recurrence and parity tests in `check.py` compare exact rational values with integer autocorrelation dot products. The profile computations use a periodized, prefix-smoothed test function, truncated sinc products, and numerical FFTs. The tabulated values are not interval enclosures. The proofs and rigorous bound on the binary periodic oscillation do not depend on those numerical values.

## Scope

The main theorems prove an exact stretched-exponential lower-tail rate, a conditional single-long-run law, negative-moment thresholds, a singular Riesz-product limit for rescaled derivative energy, its Gaussian-periodic log-frequency representation, and asymptotics for fractional derivative norms with an explicit parity correction. The paper proves the nonconstancy of the periodic factor analytically; the numerical nonvanishing of the parity coefficient at 1/2 is not independently certified. It is conventional mathematical research, not a Lean-checked or peer-reviewed paper. Literature comparison is targeted rather than an exhaustive priority search. The repository theorem catalog was consulted as context; no unverified result from it is assumed.
