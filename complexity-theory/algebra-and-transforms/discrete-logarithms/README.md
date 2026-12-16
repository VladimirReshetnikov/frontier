# Discrete logarithms

[Complexity theory](../../README.md) · [Algebra and transforms](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Source archive dates](../../../REGISTRY.md)

Choose by group. The binary-field package contains a [guide in English](binary-logarithms/README.en.md), an alternative [vector-bundle argument](binary-logarithms/paper/bundles/README.md) and Lean developments. Use the elliptic-curve paper for a point expressed in the subgroup of one generator.

## Papers

The numbers match the [overview](../../complexity-overview.tex). Follow a title for supporting programs and data.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 34 | [Binary fields and the unknown logarithm scale](binary-logarithms/README.md) | Find orders and logarithms in binary fields. The main proof uses secants, the supplement uses bundles. | [PDF](binary-logarithms/output/pdf/binary-logarithms.pdf) · [TeX](binary-logarithms/paper/binary-logarithms.tex) |
| 35 | [Isolating a logarithm on an elliptic curve](hexagon-source/README.md) | Trace the elliptic-net test, digit isolation and the assumptions on the field representation. | [PDF](hexagon-source/main.pdf) · [TeX](hexagon-source/main.tex) |

## Further results · 282

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 282 | [Optimal generic information from discrete logarithms](generic_information_law/README.md) | Approximates the full generic information curve by revealing prime-power components in order of underlying prime size. The random-prime limit assumes the Poisson–Dirichlet law for prime predecessors. | [PDF](generic_information_law/generic_information_law.pdf) · [TeX](generic_information_law/generic_information_law.tex) |

## Related topics

[Tensors, matrices and data movement](../../tensors/rank-and-data-movement/README.md) · [Computational number theory and lattice algorithms](../computational-number-theory/README.md)

The weighted-incidence and vector-bundle arguments use identical copies of [the interpolation source](binary-logarithms/paper/interpolation.tex). Keep both proof routes. The main algorithm also specifies the exact order of the base. The copies can be compared with the [library checks](../../review_checks.py).
