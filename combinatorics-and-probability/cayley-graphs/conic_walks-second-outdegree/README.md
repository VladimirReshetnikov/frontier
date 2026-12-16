# The first two connected outdegrees of periodic Cayley walks

[Topic](../README.md) · [PDF](conic_walks.pdf) · [TeX](conic_walks.tex)

For a prime p ≡ 3 modulo 4 and dimension d ≥ 3, the prescribed spacing is p^(d−2)√(−p). The paper determines both smallest connected outdegrees, the equivalence classes attaining them, the spectra and the labelled counts in every dimension. At p = 3 the second degree has a second class starting in dimension four.

For fixed spacing p√(−p) in higher dimension see [Cartesian products](../conic_walks-cartesian-products/README.md) and [the seven- and eleven-element fields](../periodic-cayley-walks/README.md).

## Exact checks

- [Character counts and constructions](check.py) and [results](checks.json) cover conics, three-line walks and both ternary classes in dimension four.
- [Integer scores and exhaustive ternary enumeration](verification.py) and [results](verification.json) also give the connected size distribution and the minimizer orbit for the three-dimensional ternary case.
