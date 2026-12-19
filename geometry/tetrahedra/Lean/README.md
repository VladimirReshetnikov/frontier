# Enclosing tetrahedra in Lean 4

[Tetrahedra guide](../README.md) · [T09 paper](../tetrahedral_star_contacts/star_contacts.pdf) · [Paper source](../tetrahedral_star_contacts/star_contacts.tex) · [Lean entry point](EnclosingTetrahedron.lean) · [Proof modules](EnclosingTetrahedron/README.md)

The strongest general three-dimensional bound in the default build gives a factor of **1350/229**, about **5.89520**. The proof combines opposite supporting points with the joint gap maximizer from [T37](../tetrahedral_gap_products/tetrahedral_gap_products.tex). Both choices give four inequalities from tilted tetrahedra. Two tangent lines to the logarithm control the combined effect of the four largest gaps, one per column.

Start with the [proof guide](GAP-STARS.md) for the derivation and [Six.lean](EnclosingTetrahedron/Six.lean) for the final argument. The proof uses only the standard Lean axioms. The [optional external check](External/README.md) independently replays a partition estimate in T57. The stronger bound reported in [T58](../tetrahedral_john_duality/README.md) remains outside the formalized results.

## Enclosing simplices in arbitrary dimension

**Every dimension $d\ge 3$.** [Uniform.enclosing_simplex](EnclosingTetrahedron/UniformHull.lean) constructs a minimizing enclosure for every compact convex body with nonempty interior. [Uniform.unrestricted](EnclosingTetrahedron/UniformHull.lean) proves

$$
\rho(K)\le\frac{d^{d-1}}{\max\left\{(d-1)!,\,(d-1)((d-2)/2)^{d-1}\right\}^{1/d}}<d^{d-1}.
$$

The [proof guide](UNIFORM-BOUNDS.md) explains the determinant estimates and the disjoint simplices that prove the finite hull inequality. The separate [polar estimate](EnclosingTetrahedron/UniformPolar.lean) still has explicit geometric hypotheses.

The [four-dimensional paper](../enclosing_simplices_R4/enclosing_simplices_R4.pdf) includes results in all dimensions. The following Lean theorems use plain real coordinates and Lebesgue measure. The [module guide](EnclosingTetrahedron/README.md#enclosing-simplices) explains the proof order.

- [Simplex.minimum_eq_hull_inf](EnclosingTetrahedron/SimplexHull.lean) identifies the determinant formulation with the infimum over convex hulls of affinely independent vertices.
- [Simplex.ratio_prism and Simplex.ratio_cone](EnclosingTetrahedron/SimplexRatios.lean) settle the exact ratios for a compact nonempty base. In base dimension $n>0$, extrusion by a unit interval multiplies the ratio by $((n+1)/n)^n$. Adding an apex preserves it. The cone is parametrized by all segments from the base to the apex. The projection of the apex need not lie inside the base. [Affine invariance](EnclosingTetrahedron/SimplexAffine.lean) handles changes of coordinates. Use the ratio for bodies of positive volume.
- [Simplex.minimum_cube](EnclosingTetrahedron/SimplexMinimum.lean) gives $n^n/n!$ by induction. In four dimensions the parallelotope, tetrahedral prism and cube pyramid have respective ratios $32/3$, $64/27$ and $9/2$.

**Unrestricted four-dimensional bound.** [Sections.enclosing_simplex_four](EnclosingTetrahedron/LayerComparison.lean) starts with a compact convex $K\subseteq\mathbb R^4$ with nonempty interior. It supplies five affinely independent vertices whose convex hull contains $K$, attains the minimum and has Lebesgue volume at most $(256000000/8135759)|K|$. Use `Sections.ratio_bound` for the ratio alone.

1. [SectionGeometry](EnclosingTetrahedron/SectionGeometry.lean) constructs five common sections in a minimizing frame. Put $A=\sum_i a_i-4$ for the five coordinate widths. Subtract twice the ten missing projection areas from $A^2$ to obtain `Frame.projected`. The [scalar proof](EnclosingTetrahedron/CommonSections.lean) gives at least $8.135759+(33/1250)(A-4)^2$ for $A\le33/4$. Three fixed tangents give $7+A/4$ for $A\ge8$.
2. [ParallelVolume](EnclosingTetrahedron/ParallelVolume.lean) bounds the volume after adding a dilated simplex. [LayerComparison](EnclosingTetrahedron/LayerComparison.lean) covers the omitted region by planar losses and a remainder of at most linear growth. Comparing the quadratic terms proves `Frame.compare`, the upper bound on `Frame.projected` by normalized body volume.

[FiveSections.optimal](EnclosingTetrahedron/FiveSections.lean) proves the exact optimum of the equal-volume relaxation from its own scalar inputs. The symmetric integer subdivision is external. Neither is needed for the unrestricted bound.

Run `lake build EnclosingTetrahedron.LayerComparison` for the complete unrestricted proof or `lake build EnclosingTetrahedron.Audit` for the project-wide axiom check.

## Main results

In [Normalization.lean](EnclosingTetrahedron/Normalization.lean), `minEnclosingVol K` is the infimum of the volumes of tetrahedra containing `K`. Each tetrahedron is the convex hull of four affinely independent points. The module also proves that a minimum exists for compact sets with nonempty interior.

All names below belong to the namespace `EnclosingTetrahedron`.

- [`enclosing_tetrahedron_bound_joint_stars`](EnclosingTetrahedron/Six.lean) proves `minEnclosingVol K ≤ (1350 / 229) * (volume K).toReal`. The weaker factor `6750/1129` follows as `enclosing_tetrahedron_bound_gap_stars`. The factor-six corollary is `enclosing_tetrahedron_bound_six`.
- [`enclosing_tetrahedron_bound_gap_product`](EnclosingTetrahedron/GapBound.lean) gives the independent analytic bound $9/\sqrt[3]{2}$ of T37, Sections 2–4. The proof uses a triangle of large weight in the directed gap matrix.

The original T09 proof, its rational refinement and the cube result remain in [TemplateAndMain.lean](EnclosingTetrahedron/TemplateAndMain.lean).

- [`EnclosingTetrahedron.enclosing_tetrahedron_bound_sharper`](EnclosingTetrahedron/TemplateAndMain.lean#L1151) proves that every compact convex `K ⊆ ℝ³` with nonempty interior satisfies `0 < minEnclosingVol K < (33750 / 3839) * (volume K).toReal`.
- [`EnclosingTetrahedron.enclosing_tetrahedron_bound`](EnclosingTetrahedron/TemplateAndMain.lean#L1466) recovers the T09 factor `27000 / 3071` as a corollary.
- [`EnclosingTetrahedron.unitCube_minEnclosingVol`](EnclosingTetrahedron/TemplateAndMain.lean#L1603) proves `minEnclosingVol unitCube01 = 9 / 2` for the unit cube `[0, 1]³`.

Taking the supremum of the volume ratio over all such bodies gives the interval $9/2 \le v_* \le 1350/229$. The [conjecture described on MathWorld](https://mathworld.wolfram.com/TetrahedronCircumscribing.html) is that parallelepipeds, including the cube, attain this supremum.

## Build and check

With [Leap](https://github.com/zksecurity/leap) installed, run these commands in a Linux checkout, including WSL. The first target verifies the dimension-independent bound. The second checks all the public results listed in [Audit](EnclosingTetrahedron/Audit.lean).

```sh
cd geometry/tetrahedra/Lean
leap -j 2 build EnclosingTetrahedron.UniformHull
leap -j 2 build EnclosingTetrahedron.Audit
```

For a stock Lean build, install Lean through [elan](https://github.com/leanprover/elan). From the Frontier repository root, run

```sh
cd geometry/tetrahedra/Lean
lake exe cache get
lake build
```

The [toolchain](lean-toolchain) selects Lean 4.36.0. The [Lake configuration](lakefile.toml) requires Mathlib v4.36.0 and the [manifest](lake-manifest.json) pins its transitive dependencies. The cache command downloads prebuilt dependencies. Lake stores downloads and generated build files in the ignored `.lake/` directory.

With the dependencies already present, `lake build EnclosingTetrahedron.Six` checks just the new bound and its prerequisites. Use `import EnclosingTetrahedron.Six` to access it without loading the older tilted-star estimates or the T57 partition statement.

The default build includes [Audit.lean](EnclosingTetrahedron/Audit.lean). To display the dependencies of selected main theorems again, run this from the same directory after building.

```sh
lake env lean EnclosingTetrahedron/Audit.lean
```

Each `#print axioms` should list only `propext`, `Classical.choice` and `Quot.sound`. The audit also checks the transitive dependencies of the principal intermediate results. An unexpected axiom fails the build. The optional Python driver uses its own allowlist and creates its one additional declaration in a temporary file.

To use the results in this project, import the [public module](EnclosingTetrahedron.lean).

```lean
import EnclosingTetrahedron

#check EnclosingTetrahedron.enclosing_tetrahedron_bound_joint_stars
#check EnclosingTetrahedron.enclosing_tetrahedron_bound_gap_stars
#check EnclosingTetrahedron.enclosing_tetrahedron_bound_six
#check EnclosingTetrahedron.enclosing_tetrahedron_bound_gap_product
#check EnclosingTetrahedron.enclosing_tetrahedron_bound_sharper
#check EnclosingTetrahedron.enclosing_tetrahedron_bound
#check EnclosingTetrahedron.unitCube_minEnclosingVol
```

## Source and reading order

The project builds on [ProveIt at revision 734ca6d](https://github.com/VladimirReshetnikov/ProveIt/tree/734ca6d57353663146439e54b2dacb56b54c7079/Geometry/EnclosingTetrahedron/Lean). References to `report.tex` in the inherited modules correspond to [star_contacts.tex](../tetrahedral_star_contacts/star_contacts.tex) here. The [module guide](EnclosingTetrahedron/README.md) maps the proof to the section numbers in that paper. For the T09 refinement alone the normalized volume threshold is `3.0712`. [Certificates.lean](EnclosingTetrahedron/Certificates.lean) checks the updated rational witnesses directly in Lean. The paper's separate [Python verifier](../tetrahedral_star_contacts/verify.py) checks the original paper constants and template geometry.
