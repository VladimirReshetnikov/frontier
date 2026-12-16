# The first distinguishing prime is an exact observation threshold

Open `prime_observation.pdf` for the nine-page paper. Theorem 1 classifies the Gaussian path laws on a finite union of observed intervals. Theorem 3 gives the conductor and prime-power readouts. Corollary 5 gives the compact countable observation set with two accumulation points.

The analytic input is the critical-line theorem for primitive Dirichlet characters. The paper identifies the residue denominator from ProveIt's weighted prime remainder and gives a human-readable proof of the new probabilistic statements.

## Rebuild

With a standard pdfLaTeX installation, run these commands in this directory.

```sh
pdflatex -interaction=nonstopmode -halt-on-error prime_observation.tex
pdflatex -interaction=nonstopmode -halt-on-error prime_observation.tex
```

The bibliography is in the TeX source. The paper needs no external figures, data, or bibliography processor.

## Reproduce the numerical experiment

Install NumPy, SciPy and mpmath in a Python 3 environment, then run the following command.

```sh
python checks/check_prime_covariation.py
```

The script verifies the zeta arithmetic covariance, prints finite-mesh expectations and root-mean-square fluctuations, and simulates one proper complex Gaussian path with a fixed seed. For arithmetic checks alone, use `--no-path`. The companion note gives the covariance normalization and interpretation. Floating-point linear algebra may change the final digits across platforms.
