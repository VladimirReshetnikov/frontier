# The complexity of ordinal arithmetic below ε₀

[Topic](../README.md) · [Paper](ordinal_arithmetic.pdf) · [LaTeX source](ordinal_arithmetic.tex) · [Overview](../../../complexity-overview.pdf)

Use the corollary in Section 4 for equivalence with linear-time integer multiplication. Section 9 gives the linear work space option for length and symbol access.


The paper develops ordinary ordinal addition, multiplication and exponentiation in hereditary Cantor normal form with binary coefficients. Page 2 links to the results by task. All sections and the bibliography are in one LaTeX file.

## Build the paper

The PDF is included. To reproduce it with a full TeX Live installation, run the following commands from the directory containing this file. The third pass stabilizes page references if the first pass changes the layout. No external graphics, downloaded data or bibliography processor are needed.

```sh
pdflatex -halt-on-error -interaction=nonstopmode ordinal_arithmetic.tex
pdflatex -halt-on-error -interaction=nonstopmode ordinal_arithmetic.tex
pdflatex -halt-on-error -interaction=nonstopmode ordinal_arithmetic.tex
```

## Check the formulas

Use Python 3.10 or later with assertions enabled. The tests use the standard library and fixed seeds. The distributed files were checked with Python 3.12.16.

```sh
python3 check.py
python3 counts.py
```

The first command checks arithmetic, enumeration, the two power families, length prediction, indexed access, the reciprocal reduction, the table computations and ordered matrix products. The second prints the initial counts, a numerical approximation of the singularity, exact rational sign tests, and the product maxima. The tests are examples and consistency checks. The proofs are in the paper.

## Use the code

- `cnf.py` supplies the codec, arithmetic operations, power iterator, length and index queries, and integer reduction.
- `counts.py` supplies the exact counting recurrence, width and product maximum calculations, and the rational certificate.
- `batches.py` implements the reductions for length tables and ordered matrix products.
- `check.py` contains the test suite and independent calculations for comparison.

Each ordinal is a tuple of (exponent, positive integer) pairs in decreasing order of exponent. The empty tuple denotes zero. Use `decode` to check a serialized string before calling arithmetic on it. Query indices are zero-based. The ordered matrix routine separately uses vectors of coefficients in increasing order of degree.

```python
from cnf import ONE, OMEGA, add, nat, power_size, PowerQuery
from cnf import multiply_via_length
from batches import dominance_embedding, product_lengths
from counts import counts, envelope

a = add(OMEGA, ONE)
b = nat((1 << 10000) - 1)
q = PowerQuery(a, b)
assert q.length == 1 + 10004 * (1 << 10000)
assert q.at(q.length - 1) == ']'
assert power_size(nat(3), nat(20)) == 4 + (3**20).bit_length()
assert multiply_via_length(37, 53) == 1961

left, right, baseline = dominance_embedding([[3, 1]], [[2], [2]])
assert product_lengths(left, right, block=2)[0][0] - baseline == 1
assert envelope(128, counts(40)) == (585, 8, 57)
```

## Implementation scope

A complete expansion can exhaust time or memory even on very small inputs. Use `power_size` for any base or `PowerQuery` and `power_term_at` for an infinite base. The latter reads a term directly. `power_terms` iterates over terms and `power` stores the full expansion.

The examples use Python integers, tuple operations, doubling for suffix sorting, and a schoolbook matrix kernel. They demonstrate the reductions and do not implement the fastest machine-specific multiplication and sorting algorithms used in the asymptotic proofs. Python recursion limits and numeric precision limits apply. The external Lean developments are referenced in the bibliography and are not required to build or test the package.
