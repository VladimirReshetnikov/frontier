# Integral Gram determinant minima

[Geometry and topology](../README.md) · [Library](../../README.md) · [Source dates](../../REGISTRY.md)

For a rank-two integer matrix, fixing the number of zero two-column minors constrains its possible Gram determinant. Dividing by the squared gcd of all minors removes a lattice scaling factor.

## Papers and reading order

The algebraic limit paper reduces every interior density to finitely many directions on compact intervals. For densities from 5/36 up to one half, the sharp phase formulas evaluate the minimum explicitly and locate the change of slope at one sixth.

| Study and reading guide | Research question and result | Files |
| --- | --- | --- |
| [Sharp phases of the integral Gram determinant](integral_gram_phases/README.md) | For rank-two integer matrices with n columns and z vanishing two-column minors, let z/n² tend to c in [5/36,1/2). The least Gram determinant normalized by the squared minor gcd and n² tends to 1−4c up to c = 1/6 and to 1/2−c thereafter. | [PDF](integral_gram_phases/paper.pdf) · [TeX](integral_gram_phases/paper.tex) |
| [Algebraic limits of integral Gram determinants](gram-limits/README.md) | For rank-two integer matrices with n columns and z vanishing two-column minors, the least normalized Gram determinant divided by n² converges when z/n² tends to a value strictly between zero and one half. The limit is piecewise algebraic of degree at most six on compact interior intervals. The Gram phase formulas evaluate part of the general algebraic limit explicitly for densities at least 5/36. Sparse rescaling handles polynomial noise symmetries excluded by the optimal unscaled evaluation theorem. | [PDF](gram-limits/paper.pdf) · [TeX](gram-limits/paper.tex) · [Shared files](../../source-manifests/bundles/proveit_algebraic_limits_and_sparse_repair/README.md) |

## Related topics

[Spanning trees and sandpile ranks in graph towers](../../number-theory/graph-towers/README.md) · [Rank and nullity laws over finite fields](../../combinatorics-and-probability/matrix-rank-laws/README.md) · [Ehrhart numerators and fractional matchings](../lattice-polytopes/README.md) · [Dissections and color patterns](../discrete-geometry/README.md)
