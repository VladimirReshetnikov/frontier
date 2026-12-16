# Euclidean Ramsey recognition and derivative tests

[Up one level](../README.md) · [Library](../../../README.md) · [Source dates](../../../REGISTRY.md)

The available coordinate information determines how Ramsey recognition can be decided. Approximation oracles lead to a computability threshold, while exact algebraic relations or one-parameter formulas permit finite tests under the tensor criterion.

**Reading order.** For oracle hardness start with the seven-point circle example. For exact coordinates read the higher-order obstruction hierarchy before the uniform jet bound. The required derivative order can grow with dimension, yet a dimension-only bound suffices when the coordinate field has transcendence degree at most one.

## Papers

| Paper and guide | Problem and result | Files | Source date (Pacific) |
| --- | --- | --- | --- |
| [Information complexity of Euclidean Ramsey recognition](ramsey_recognition_research/README.md) | Under the tensor criterion, approximation-oracle recognition has the strong Weihrauch degree of deciding whether a binary stream has finitely many ones. Supplying the full ideal of coordinate relations instead gives a terminating algebraic algorithm. | [PDF](ramsey_recognition_research/paper.pdf) · [TeX](ramsey_recognition_research/paper.tex) | 2026-12-02 |
| [Higher-order obstructions to Euclidean Ramsey configurations](ramsey_jet_hierarchy/README.md) | The tensor criterion translates into a hierarchy of derivative tests. Examples with dihedral symmetry show that the required order grows with dimension, while rational curves admit a test depending on rank and degree. | [PDF](ramsey_jet_hierarchy/paper.pdf) · [TeX](ramsey_jet_hierarchy/paper.tex) | 2026-12-02 |
| [Degree-independent jet tests in fixed dimension](ramsey_uniform_jet_bound/README.md) | Combining the tensor criterion with Wronskians and local Smith form bounds the derivative order solely by affine dimension when the coordinate field has transcendence degree at most one. This yields an arithmetic algorithm on rational straight-line descriptions. | [PDF](ramsey_uniform_jet_bound/paper.pdf) · [TeX](ramsey_uniform_jet_bound/paper.tex) | 2026-12-02 |

## Related topics

[Helly numbers and generic Euclidean Ramsey thresholds](../ramsey-thresholds/README.md) · [Algebraic anchors and Ramsey sets on spheres](../ramsey-anchors/README.md) · [Automata, search and proof systems](../../../complexity-theory/computation-and-information/models-and-reductions/README.md)
