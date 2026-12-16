# Exact sparse root counts at every cyclotomic boundary

[Topic](../README.md) · [PDF](report.pdf) · [TeX](report.tex)

For q = p^b, b ≥ 1, the maximum at depth 1/(p^(b−1)(p−1)) is q times the maximum at depth p/(p−1). Through p² terms, every extremizer uses one class modulo q. At exactly p² terms, the quotient sum must also be nonzero modulo p. Mixed supports can maximize at p²+1 terms.

For the two spectra at the threshold see the [prime-square theorem](../padic-square-threshold/README.md). Sections 5–6 prove the converse for all levels and the small-budget table, including the binary case. [Rigidity checks](check_rigidity.py) test 8,251 supports and the six-root collision. The [prime-cube checks](verify-prime-cube.py) cover the small-budget table and Newton elimination at the first two levels. See the [recorded results](prime-cube-results.txt).

## Files

- [`README.txt`](README.txt)
- [`replay-results.txt`](replay-results.txt)
- [`SHA256SUMS`](SHA256SUMS)
- [`verify.py`](verify.py)
