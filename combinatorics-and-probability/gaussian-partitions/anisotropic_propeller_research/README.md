# An anisotropic Gaussian propeller law

[Gaussian partitions](../README.md) · [Paper](anisotropic_propeller.pdf) · [TeX](anisotropic_propeller.tex) · [Inputs](SOURCES.md)

For a positive semidefinite weight of rank at most two, the maximizing partition changes from two halfspaces to three sectors when the smaller eigenvalue exceeds two thirds of the larger one. The paper gives two derivations of the energy formula, recovers the full planar moment spectrum by deterministic radial switching and characterizes equality in the low-trace envelope.

For small positive correlation, distinguish the unrestricted cubic lower bound in Theorem 10 from the sharp asymptotic for **symmetric sectors** in Theorem 11. The exact transition for arbitrary partitions remains open. The high-trace estimates use the stated all-dimensional isotropic propeller theorem. Binary comparisons use Borell’s inequality.

## Files and reproduction

Build twice with pdfLaTeX or run `make paper`. The [figure](phase_diagram.pdf) is included. The [Makefile](Makefile) also provides a `verify` target using [these Python dependencies](requirements.txt).

- [Angle and Hermite checks](verify_and_plot.py) produce the figure and [recorded comparisons](verification.txt).
- [Additional quadrature checks](verify.py) give a [sector plot](sector_diagram.pdf), [recorded output](quadrature.txt) and [critical-noise comparisons](critical_noise_checks.csv). The truncation bound in the table excludes rounding errors.

The checks illustrate the formulas. The proofs of the optimization and limiting statements are in the paper. [File digests](SHA256SUMS) cover the manuscript and supporting files.
