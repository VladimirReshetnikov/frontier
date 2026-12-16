# Exact compilation of finite-state constraints

[Topic](../README.md) · [Paper](subexponential_sat_progress.pdf) · [LaTeX source](subexponential_sat_progress.tex) · [Overview](../../../complexity-overview.pdf)

The compiler encodes each ordered deterministic state path with a unique extension. Theorem 7.3 accounts for wires. Corollary 7.8 uses the [SAT contraction theorem](../subexponential_sat/README.md), with time coefficients 3.131 in polynomial space and 1.987 with stored tables. The schedules in Sections 5 and 6 have separate, explicit finite certificates.

[Sections](sections/README.md) · [Code](code/README.md) · [Plans and hull](data/README.md) · [Certificates](results/README.md) · [Figures](figures/README.md) · [Sources](provenance/README.md)

## Reproduce the finite checks

Requirements: Python 3 and a C++17 compiler named `g++`. No third-party Python
packages, numerical optimizer, network access, or theorem prover are required.

From this directory run:

```sh
python3 code/run_all.py
```

The runner checks the rational hull, cyclic portfolios, both schedules, the
compiler semantics, and coefficient packing. It writes fresh receipts under
`results/`. The C++ program uses exact bounded integer arithmetic for the large
finite support maxima; the Python checker independently reconstructs attaining
witnesses. Schedule checks use rational enclosures, with no floating-point
comparison deciding an inequality. Small network contractions are evaluated by
exhaustive enumeration only to check compiler semantics.

The submitted run passed all six checkers. See the paper's verification section
and `results/replay.json` for the precise scope.

## Build the paper

With Tectonic installed:

```sh
tectonic subexponential_sat_progress.tex
```

A standard LaTeX installation with PDF output also suffices. Run it enough times
to resolve cross-references. The precomputed PDF figure is supplied. Regenerating
the optional figure with `python3 code/plot_backend.py` requires Matplotlib; it is
unnecessary for either verification or compilation.


## Verification scope

The finite checks certify the schedules on their stated inputs. The asymptotic theorems also use the cited contraction and multiplication arguments. The [manifest](MANIFEST.sha256.json) lists the files and digests.
