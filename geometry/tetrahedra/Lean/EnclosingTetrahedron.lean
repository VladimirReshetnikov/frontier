import EnclosingTetrahedron.Certificates
import EnclosingTetrahedron.FourierMotzkin
import EnclosingTetrahedron.PolytopeVolume
import EnclosingTetrahedron.MixedVolume
import EnclosingTetrahedron.Normalization
import EnclosingTetrahedron.DirectionalBounds
import EnclosingTetrahedron.TemplateAndMain
import EnclosingTetrahedron.Six
import EnclosingTetrahedron.Partition104
import EnclosingTetrahedron.SimplexHull
import EnclosingTetrahedron.SectionGeometry

/-!
# EnclosingTetrahedron — Enclosing simplices and tetrahedra

- Simplex.minimum_eq_hull_inf identifies the general volume infimum.
- Simplex.ratio_prism and Simplex.ratio_cone give exact product laws.
- Simplex.parallelotope_four gives 32/3 for every four-dimensional parallelotope.
- CommonSections.improved and FiveSections.optimal solve the indicated
  scalar inequalities, conditional on the geometric inputs in the paper.

The default library contains no externally trusted arithmetic declarations.

- `EnclosingTetrahedron.enclosing_tetrahedron_bound_joint_stars`:
  Joint control of four column maxima gives the factor `1350 / 229`.
- `EnclosingTetrahedron.enclosing_tetrahedron_bound_gap_stars`:
  Two choices of gaps and tilted tetrahedra give the factor `6750 / 1129`.
- `EnclosingTetrahedron.enclosing_tetrahedron_bound_six`:
  The corresponding factor-six statement.
- `EnclosingTetrahedron.enclosing_tetrahedron_bound_gap_product`:
  The analytic bound `9 / ∛2` from Sections 2–4 of T37.
- `EnclosingTetrahedron.enclosing_tetrahedron_bound_sharper`:
  Retuning the rational parameters yields an upper bound of `33750 / 3839`.
- `EnclosingTetrahedron.enclosing_tetrahedron_bound`:
  For every compact convex body `K ⊆ ℝ³` with nonempty interior,
  `0 < minEnclosingVol K` and `minEnclosingVol K < (27000 / 3071) * (volume K).toReal`.
- `EnclosingTetrahedron.unitCube_minEnclosingVol`:
  For the unit cube `[0, 1]³`, `minEnclosingVol unitCube01 = 9 / 2`.
-/
