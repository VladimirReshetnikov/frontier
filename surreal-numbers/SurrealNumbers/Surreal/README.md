# Lean formalization of the surreal numbers

[Project guide](../README.md) · [Project configuration](../lakefile.toml) · [Formalization ledger](../docs/FORMALIZATION.md) · [Surreal numbers in the library](../../README.md)

The supplied project pins Lean and Mathlib 4.36.0. Its [umbrella module](../Surreal.lean) imports the library. The [audit target](../SurrealAudit.lean) checks dependencies on axioms in the selected namespaces. Start with a statement in the ledger, then read the hypotheses of the corresponding declaration. A module about a paper need not cover every claim in that paper.

## Where to look

- [Foundations](Foundations/README.md) · 188 modules. Start with the sign-sequence construction, the field operations, birthdays, infinite and infinitesimal elements. For the connection to arithmetic, look for the modules beginning with Omnific.
- [Algebra](Algebra/README.md) · 281 modules. Look here for algebraic and logical tools used in multiple reports, including Diophantine systems, polynomial factorizations, definability, valuations and reconstruction.
- [HahnSeries](HahnSeries/README.md) · 164 modules. Look here for supports, summability and valuation arguments about series. Check the coefficient field and the support order before applying a lemma to a particular surreal model.
- [Surcomplex](Surcomplex/README.md) · 297 modules. Look here for functions, analytic and geometric constructions, including the coordinate calculations for the circumcircle of a triangle.

## Connections with the Ramsey papers

- For the standard-part homomorphism and its kernel, start with [SignSequenceStandardPart](Foundations/SignSequenceStandardPart.lean). These operations identify the real picture at one scale.
- [OmnificIntegers](Foundations/OmnificIntegers.lean) and [OmnificResidues](Foundations/OmnificResidues.lean) treat constant coefficients and quotient arithmetic. The [omnific lattice argument](../../distance-geometry/ramsey-triangles/ramsey_triangles.pdf#page=11) uses parity of a constant coefficient.
- [TriangleCircumcircle](Surcomplex/TriangleCircumcircle.lean) treats the side-product identity. [SymmetricHeightTriangle](Surcomplex/SymmetricHeightTriangle.lean) proves that infinitesimal height can produce infinite circumradius. The [triangle paper](../../distance-geometry/ramsey-triangles/README.md) adds the coloring conclusion.

These files provide geometric and arithmetic prerequisites. The new coloring theorems have separate written proofs. The [vendored dependency](../vendor/README.md) supplies combinatorial game constructions.
