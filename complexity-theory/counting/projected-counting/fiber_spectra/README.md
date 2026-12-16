# Exact counting through multiplicity spectra

[Topic](../README.md) · [Paper](fiber_spectra.pdf) · [LaTeX source](fiber_spectra.tex) · [Overview](../../../complexity-overview.pdf)

Use Sections 1–5 to count projected CNF solutions and recover positive fiber sizes from collision moments. A visible-only clause needs one copy. Section 6 treats joint profiles, total variation and coupling. Section 7 proves the sharp prefix bounds. Section 8 handles polynomial images.

For circuit images, signed tables and algebraic measurements, start with Sections 9–12. Section 13 applies simultaneous transfers to matchings and connected sets. See the [quantum and structured checks](quantum/README.md). For a single uniform output with unbounded diversity, see [uniform projection](../perfect_projection/README.md).

## Reproduce the exact checks

Python 3.10 or later is sufficient. There are no third-party Python packages.

```sh
python3 -B verify.py
python3 -B example.py
```

The second command rewrites `example_certificate.json`, containing the
worked polynomial example and a circuit-law comparison. `CHECKS.txt` records
the verification output from preparing this archive.

The checks include all 256 relations on three variables under two visible
orders, plus 43 additional cases; 107 explicit histogram cases; large
integer roots; exact joint and coupling laws; and all numerical arithmetic
examples. They independently enumerate small truth tables or exact ticket
spaces to establish expected answers. They are finite validation, not
proofs of the asymptotic running time.

## Compile the paper

With a normal TeX Live installation and `latexmk`:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error fiber_spectra.tex
```

Alternatively, with Tectonic and its standard bundle available:

```sh
tectonic --keep-logs fiber_spectra.tex
```

The source uses standard mathematical packages, Palatino text and math,
TikZ for a small reduction diagram, and `hyperref` for references.
`make check`, `make example`, and `make paper` wrap these tasks; the last
uses `latexmk`.

## Implementation interfaces

`moments.py` is independent of SAT. Give `reconstruct` a callback accepting
a positive integer moment order and returning the exact moment:

```python
from moments import reconstruct, recover_histogram

histogram = {1: 18, 2: 2, 3: 7}  # Used only to simulate a moment backend.
spectrum = reconstruct(lambda j: sum(c*a**j for a, c in histogram.items()))
assert spectrum.image_size == 27
assert spectrum.degree == 3
assert recover_histogram(spectrum) == histogram
```

For an actual Boolean relation, the compiler creates the queried CNFs:

```python
from cnf import CNF
from projected import ProjectedCounter

formula = CNF(3, ((1, 2), (-2, 3)))
counter = ProjectedCounter(formula, visible=(1, 3))
print(counter.spectrum.image_size)
print(counter.unrank(0))
```

An external exact ordinary counter can be supplied as
`ProjectedCounter(formula, visible, counter=my_counter)`. It receives a
`CNF` object and must return its exact number of models, including declared
unused variables. `CNF.dimacs()` provides an ordinary DIMACS representation.

The default backend is a small memoized exhaustive DPLL counter. It is
included so the reduction is immediately executable. **It does not
implement the imported subexponential #SAT algorithm.**

For two relations with the same visible coordinate count:

```python
from distribution import JointCounter

# left and right are ProjectedCounter objects, or CNFs with visible lists.
joint = JointCounter(left, right)
print(joint.histogram)
print(joint.total_variation())          # An exact Fraction.
x, y = joint.maximal_coupling()         # Exact integer-ticket sampling.
```

Each normalized relation must have a positive total witness count. Visible
coordinates are paired in the order of the supplied lists. Reusing a learned
indicator after restricting hidden witnesses is invalid; even an integral
answer can then be wrong. The paper and tests demonstrate this boundary.

## Archive contents

| File | Purpose |
|---|---|
| `fiber_spectra.pdf` | Complete research manuscript |
| `fiber_spectra.tex` | Standalone LaTeX source |
| `moments.py` | Adaptive reconstruction, exact roots, interpolation, joint histogram |
| `cnf.py` | Replica and mixed-replica compilers, reference counter, circuit gates |
| `projected.py` | Projected prefix counts, rank/unrank, exact sampling |
| `distribution.py` | Joint classes, exact TV, distinguishing events, maximal coupling |
| `moment_checks.py` | Independent histogram and prefix-sharpness checks |
| `cnf_checks.py` | Exhaustive small-relation compiler and access checks |
| `distribution_checks.py` | Exact full ticket-law and circuit checks |
| `arithmetic_checks.py` | Polynomial, thickening, compression-invariant, quotient checks |
| `verify.py` | Runs all four suites |
| `example.py` | Writes the machine-readable example certificate |
| `example_certificate.json` | Exact moments, polynomial coefficients, histograms, TV |
| `CHECKS.txt` | Recorded verification output |
| `SOURCES.md` | Source snapshots, dependencies, and related work |
| `Makefile` | Standard build and verification commands |
| `SHA256SUMS` | SHA-256 checksums of all other distributed files |

## Scope

The new arguments are paper proofs with executable finite checks. No Lean
or Rocq formalization of the new results, or replay of the external proof
assistant builds, is claimed. The arithmetic checks do not implement the
external Frank–Tardos or fast tensor-contraction algorithms. The targeted
literature search did not locate the specific parameterized guarantees;
this is not a certification of priority. The parameter `t` can be large,
and the theorem does not give a uniform subexponential bound for every
projected counting instance.
