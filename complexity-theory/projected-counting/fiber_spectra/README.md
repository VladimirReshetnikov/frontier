# Exact counting through multiplicity spectra

**Projected CNF, statistical distance, and polynomial images**  
Research manuscript dated 13 December 2026.

The complete paper is `fiber_spectra.pdf`. Its standalone source is
`fiber_spectra.tex`; the distributed source does not require separate section
files. The proposed contribution is a parameter-sensitive exact reduction,
with explicit dependencies on the published counting and arithmetic
encoding theorems listed in `SOURCES.md` and the paper.

## Main result

For a relation `F(x,y)`, let `a_x` count the hidden witnesses of visible word
`x`. The parameter `t` is the number of **different positive values** of
`a_x`, not the number of visible outputs and not the largest fiber size.

The algorithm learns and certifies `t` adaptively. It obtains the exact
projected count and full multiplicity histogram from precisely the first
`2t+1` positive collision moments when the relation is nonempty. Each
moment is an ordinary count of a formula that shares the visible variables
and replicates only the hidden variables. No bound on `t` is an input.

For fixed-width CNF, set `N = n+(2t+1)h` and
`C = m0+(2t+1)m1`, where `m0` counts visible-only clauses. With the cited
ordinary counting algorithm, the time is

    poly(L,t) * 2^O(min{N log log N / sqrt(log N), C / sqrt(log C)}).

Logarithms are regularized at small arguments in the paper. The polynomial
factor charges all declared variables, the answers, and exact rational
algebra. Constant `t` gives the usual subexponential ordinary-counting rate
even if the positive fibers themselves are exponentially large.

The same indicator polynomial supports counts under visible prefixes,
ranking, unranking, and exactly uniform distinct-output sampling. Mixed
moments give exact joint multiplicity histograms, total variation distances,
and maximal couplings. The arithmetic application counts distinct
fixed-format polynomial images and semialgebraic equivalence classes in

    poly(H,t) * 2^O((t+1)b / sqrt(log((t+1)b))),

where `b` measures box widths. Arbitrary coefficient heights and box offsets
enter only the polynomial factor. The full paper proves the encoding,
compression, bit bounds, exact stopping certificate, and sharp consecutive
moment-prefix bounds.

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
| `SOURCES.md` | Source snapshots, dependencies, and prior-manuscript comparison |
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
