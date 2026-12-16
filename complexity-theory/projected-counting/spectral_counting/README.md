# Subexponential exact counting of circuit images and quantum supports

**Research manuscript, 13 December 2026.** Prepared by OpenAI ChatGPT for Vladimir Reshetnikov.

The complete argument is in `spectral_counting.pdf`; its editable source is `spectral_counting.tex`. The newly supplied `dense_counts` manuscript is incorporated in Section 9.

## Main result

Let `S` count the explicit coordinates and gates of a Boolean circuit. Let `D` be the number of different **positive preimage cardinalities** of its outputs. Using the quantitative exact counting theorem identified as Input 1, the paper proves an adaptive deterministic algorithm for the image cardinality with bit time

    2^{O(rho((D+1)S))} poly((D+1)L),
    rho(s) = (s+1) / sqrt(log_2(s+2)).

The same bound gives the positive fiber histogram, exact restricted counts, ranking and unranking, and expected-time uniform sampling of distinct outputs. The algorithm does not need `D` as advice.

For circuits over a fixed finite algebraic quantum gate set, the same time bound counts supported measurement outcomes when `D` is the number of different positive probabilities. Both full and partial measurement are covered. The proof explicitly reduces each exact number-field coordinate of a probability moment to the difference of two sparse #3SAT counts. It never infers exact support from a numerical approximation.

For constant `D`, the exponential term is `2^{O(S/sqrt(log S))}`. More generally, `D=o(sqrt(log S))` gives `2^{o(S)}`. The quantum problem remains #SAT-hard with at most two positive probabilities, by a polynomial-size construction whose support size is `2^n + #F`.

The sharp polynomial-space versions use the separate scalar-contraction input identified as Input 2. The source's formal scope note describes a different, weaker quantitative endpoint; the paper keeps that distinction explicit.

## Further results

- An asymmetric projected-CNF bound uses `n + (2D+1)m` variables and `(2D+1)c` clauses, preserving the distinction between visible and hidden variables.
- Full integer completion histograms allow exact counts for unique completion, universal completion, selected completion levels, and zero completion.
- A positive-moment reconstruction needs moments through order `2D+1` when diversity is unknown, or through `2B` with a promised upper bound `B`. Explicit integer examples prove sharpness for **initial consecutive moment prefixes**. This is not a lower bound for arbitrary moment queries or for algorithms inspecting the input.
- Under the supplied dense-matrix paper's simultaneous-transfer proposition, fixed-diversity instances admit exact counting of distinct matchable column sets and distinct connected induced vertex sets in `2^{O(n/sqrt(log n))} poly(L)` time and polynomial space. The structured-matrix and fixed-diversity requirements are part of these statements.

## What is established and what is imported

The manuscript proves its algebraic identities, replica constructions, coefficient encodings, exact stopping rules, resource bounds, and applications from explicitly stated source inputs. The current reference programs check finite instances independently using exact arithmetic.

The archive **does not implement the fast external counting or contraction algorithms**, does not rebuild the external Lean projects, and does not contain a formal proof of the new reductions. The reference oracles are deliberately exhaustive and intended for modest instances.

Classical power moments, fiber-product collision counts, Prony reconstruction, positive Hankel rank detection, and sparse interpolation are credited to their prior literature. The proposed research contribution is the diversity-sensitive complexity transfer and the resulting applications. A targeted prior-art search did not locate an identical complexity theorem, but global priority has not been certified. No unrestricted subexponential projected counter or polynomial-time general quantum simulator is claimed.

## Reproduce the exact checks

The Python programs use only the standard library; Python 3.10 or newer is recommended. From this directory run:

```sh
python3 run_checks.py --output checks.txt
python3 demo.py
```

The supplied `checks.txt` records a successful run. The suites cover CNF replication, unused variables, empty support, exact moment rank, integer root isolation, selected-level filters, restricted counts, rank/unrank, algebraic quantum probabilities, signed paths, partial measurement, the two-level hardness construction, matching profiles, and spanning-tree profiles. Large integer levels extend to `2^200`; the root-isolation code bisects occupied intervals instead of scanning the numerical range.

`verify_quantum.py` includes an independent ket/bra path calculation for partial measurements and examples that distinguish it from incorrectly identifying discarded output bits across replicas. `verify_structured.py` compares permanents to a subset dynamic program and tree counts to edge-subset enumeration. Empty-set tree cases are explicitly handled separately from Laplacian cofactors.

## Build the PDF

A normal TeX Live or MiKTeX installation with the standard AMS, Latin Modern, geometry, microtype, booktabs, tabularx, fancyhdr, titlesec, hyperref, and xurl packages suffices. No bibliography tool or external figure file is needed.

```sh
make pdf
```

This runs pdfLaTeX three times to settle the contents and cross-references. `make check` runs the reference suite; `make demo` prints the worked examples. `make clean` removes auxiliary LaTeX files while retaining the PDF and source.

## Reference interfaces

```python
from moments import positive_indicator, histogram_moment, support_residual
from spectrum import recover_spectrum

oracle = histogram_moment({1: 2, 4: 3})
result = positive_indicator(oracle)
assert result.distinct == 2
assert result.count == 5
assert support_residual(result.coefficients, oracle) == 0
assert recover_spectrum(result, hidden_bits=2).histogram() == {1: 2, 4: 3}
```

Polynomial coefficients are stored in increasing degree order. The constant coefficient of the positive-support indicator is zero. `positive_indicator` rejects floating-point moments; it accepts integers, fractions, and compatible exact characteristic-zero field elements. Its oracle contract requires finitely many positive real nodes with positive weights.

`max_distinct=B` is a **promised** cap, not a certificate. An incorrect cap need not be detectable from only `2B` moments. The default adaptive mode does not require that promise. `support_residual` gives an exact certificate relative to the supplied moments, not a certificate that a possibly faulty external oracle returned correct moments.

Restricted counts reuse the same polynomial only when restrictions discard visible objects while preserving their values. A restriction on hidden witnesses can change fiber cardinalities. Quantum prefix moments use the original, unnormalized probabilities.

## Files

| File | Role |
|---|---|
| `spectral_counting.tex`, `spectral_counting.pdf` | Complete manuscript |
| `moments.py` | Exact rank discovery, indicator, support and residual |
| `classical.py` | Literal CNF replication and small projection index |
| `spectrum.py` | Exact integer-level isolation, histograms, filters |
| `quantum.py` | Exact arithmetic in Q(sqrt(2)), circuits and signed paths |
| `algebra.py` | Fixed-field scalarization and signed-table checks |
| `structured.py` | Matching and connected-set reference profiles |
| `verify_classical.py`, `verify_spectrum.py` | Classical and integer-spectrum checks |
| `verify_quantum.py`, `verify_structured.py` | Quantum and graph checks |
| `run_checks.py`, `checks.txt` | Reproducible verification driver and transcript |
| `demo.py`, `Makefile` | Examples and build commands |
| `source_manifest.json` | Immutable source versions and attachment hashes |
| `sources.md` | Source roles, prior-art overlap and proof boundaries |
| `SHA256SUMS` | Checksums for the distributed files |

External repository sources and the earlier supplied archives are not redistributed. Their URLs, versions, and hashes identify the inputs used.
