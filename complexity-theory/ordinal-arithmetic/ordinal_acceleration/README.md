# Fast multiplication and ordinal arithmetic below ε₀

This package contains a self-contained follow-up paper and executable checks of its algorithms. The analysis uses ordinary ordinal operations and hereditary Cantor normal form with binary coefficients.

## Read or rebuild

Open `ordinal_acceleration.pdf`. The complete LaTeX source is `ordinal_acceleration.tex`, including the bibliography. Use a standard full TeX Live installation with Latin Modern. No other assets, bibliography program or shell escape are required.

```sh
pdflatex -halt-on-error -interaction=nonstopmode ordinal_acceleration.tex
pdflatex -halt-on-error -interaction=nonstopmode ordinal_acceleration.tex
```

## Run the checks

Use Python 3.10 or later with the standard library and assertions enabled. The supplied version was checked with Python 3.12.16.

```sh
python3 check.py
```

The tests cover the reciprocal reduction, dyadic ranks, crossing counts, cumulative length and inversion, every position of 800 expanded powers, large finite tails, finite-power lengths, two reverse reductions, batched length calculations, and ordered matrix products. Two separate fixed random seeds keep the checks reproducible.

- `cnf.py` provides the baseline CNF operations and the earlier length and access routines.
- `queries.py` contains the new power queries, certified finite coefficient lengths, and the reduction of integer multiplication to one length query.
- `batches.py` contains the ordered pair decomposition, coefficient width comparisons, length tables, dominance and occurrence encodings, and ordered ordinal matrix multiplication.
- `check.py` compares optimized formulas with direct calculations and previous algorithms.

## Examples

Run the following from this directory.

```python
from cnf import ONE, OMEGA, add, nat
from queries import PowerQuery, multiply_via_length
from batches import dominance_embedding, product_lengths

p = PowerQuery(add(OMEGA, ONE), nat((1 << 10000) - 1))
assert p.length == 1 + 10004 * (1 << 10000)
assert p.at(p.length - 1) == ']'
assert multiply_via_length(37, 53) == 1961

left, right, baseline = dominance_embedding([[3, 1]], [[2], [2]])
assert product_lengths(left, right, block=2)[0][0] - baseline == 1
```

A CNF is a tuple of pairs `(exponent, positive_integer)` in strictly decreasing exponent order. Zero is the empty tuple. Inputs to the arithmetic routines are assumed valid. A symbol index starts at zero. Use `PowerQuery` for an infinite base and `finite_bits(x, b)` for the width of a finite coefficient with x at least two. Ordered matrix entries are a separate format, vectors of coefficients in increasing degree order.

## Scope

These files implement the formulas for checking and experimentation. Python integers and sequences have different costs from the tape and word models in the paper. The examples use a simple doubling suffix sorter and a schoolbook matrix kernel. They do not implement the high-performance multiplication constructions cited in the paper. The baseline explicitly expands certain results, so reserve it for moderate examples. The external Lean projects have not been rebuilt for this package. The ordinal reductions are mathematical proofs with executable checks.
