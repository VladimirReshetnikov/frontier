# Enclosing tetrahedra in Lean 4

[Tetrahedra guide](../README.md) · [T09 paper](../tetrahedral_star_contacts/star_contacts.pdf) · [Paper source](../tetrahedral_star_contacts/star_contacts.tex) · [Lean entry point](EnclosingTetrahedron.lean) · [Proof modules](EnclosingTetrahedron/README.md)

This Lake project formalizes **T09, A Further Improvement of the Universal Tetrahedral Enclosure Bound via Averaged Near-Minimal Star Contacts**. It proves the upper bound from T09 and the exact minimum for the unit cube. The [overview](../tetrahedra-overview.pdf) follows later improvements beyond the scope of this formalization.

## Main results

In [Normalization.lean](EnclosingTetrahedron/Normalization.lean), `minEnclosingVol K` is the infimum of the volumes of tetrahedra containing `K`. Each tetrahedron is the convex hull of four affinely independent points. The module also proves that a minimum exists for compact sets with nonempty interior.

Both main theorems are in [TemplateAndMain.lean](EnclosingTetrahedron/TemplateAndMain.lean).

- [`EnclosingTetrahedron.enclosing_tetrahedron_bound`](EnclosingTetrahedron/TemplateAndMain.lean#L1151) proves that every compact convex `K ⊆ ℝ³` with nonempty interior satisfies `0 < minEnclosingVol K < (27000 / 3071) * (volume K).toReal`.
- [`EnclosingTetrahedron.unitCube_minEnclosingVol`](EnclosingTetrahedron/TemplateAndMain.lean#L1595) proves `minEnclosingVol unitCube01 = 9 / 2` for the unit cube `[0, 1]³`.

Taking the supremum of the volume ratio over all such bodies gives the interval $9/2 \le v_* \le 27000/3071$. The [conjecture described on MathWorld](https://mathworld.wolfram.com/TetrahedronCircumscribing.html) is that parallelepipeds, including the cube, attain this supremum.

## Build and check

Install Lean through [elan](https://github.com/leanprover/elan). From the Frontier repository root, run

```sh
cd geometry/tetrahedra/Lean
lake exe cache get
lake build
```

The [toolchain](lean-toolchain) selects Lean 4.32.0. The [Lake configuration](lakefile.toml) requires Mathlib v4.32.0 and the [manifest](lake-manifest.json) pins its transitive dependencies. The cache command downloads prebuilt dependencies. Lake stores downloads and generated build files in the ignored `.lake/` directory.

The default build includes [Audit.lean](EnclosingTetrahedron/Audit.lean). To display the dependencies of the two main theorems again, run this from the same directory after building.

```sh
lake env lean EnclosingTetrahedron/Audit.lean
```

Each `#print axioms` should list only `propext`, `Classical.choice` and `Quot.sound`. The commands print the dependencies for inspection. An unexpected axiom does not automatically fail the build.

To use the results in this project, import the [public module](EnclosingTetrahedron.lean).

```lean
import EnclosingTetrahedron

#check EnclosingTetrahedron.enclosing_tetrahedron_bound
#check EnclosingTetrahedron.unitCube_minEnclosingVol
```

## Source and reading order

The nine Lean files match [ProveIt at revision 734ca6d](https://github.com/VladimirReshetnikov/ProveIt/tree/734ca6d57353663146439e54b2dacb56b54c7079/Geometry/EnclosingTetrahedron/Lean). References to `report.tex` in their comments correspond to [star_contacts.tex](../tetrahedral_star_contacts/star_contacts.tex) here. The [module guide](EnclosingTetrahedron/README.md) maps the proof to the section numbers in that paper. The paper's separate [Python verifier](../tetrahedral_star_contacts/verify.py) checks its finite arithmetic and template geometry.
