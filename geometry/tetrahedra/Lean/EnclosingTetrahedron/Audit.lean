import EnclosingTetrahedron
import Lean.Util.CollectAxioms

/-!
# Assumption Audit for `EnclosingTetrahedron`

Report the transitive dependencies of the public theorems. The build fails
on any axiom beyond propext, Classical.choice and Quot.sound, including
admitted proofs, compiler-dependent decisions and external replay assumptions.
-/

open EnclosingTetrahedron

run_cmd do
  let allowed := [``propext, ``Classical.choice, ``Quot.sound]
  for thm in [``enclosing_tetrahedron_bound_sharper, ``enclosing_tetrahedron_bound,
      ``unitCube_minEnclosingVol, ``gapProduct_ge_one, ``gap_corner_bound,
      ``edge_support_sum_le, ``edge_support_sum_le_of_nonneg, ``exists_gap_tangent,
      ``gapDet_le, ``GapStar.bound, ``normalized_lower_gap_stars,
      ``gap_loss_bound, ``joint_cube, ``direct_stars, ``normalized_lower_joint_stars,
      ``enclosing_tetrahedron_bound_joint_stars,
      ``enclosing_tetrahedron_bound_gap_product, ``enclosing_tetrahedron_bound_gap_stars,
      ``enclosing_tetrahedron_bound_six, ``first_pass_scale, ``t57_of_normalized,
      ``t58_of_normalized, ``T57.reserve_of_partition104, ``T57.cubic_target,
      ``Simplex.minimum_eq_hull_inf,
      ``Simplex.minimum_eq_volume_inf,
      ``Simplex.minimum_transform,
      ``Simplex.volume_standard,
      ``Simplex.ratio_transform,
      ``Simplex.minimum_cone,
      ``Simplex.minimum_prism,
      ``Simplex.minimum_cube,
      ``Simplex.minimum_cube_four,
      ``Simplex.cube_pyramid_four,
      ``Simplex.simplex_prism_four,
      ``Simplex.ratio_prism_four,
      ``Simplex.ratio_cube_four,
      ``Simplex.parallelotope_four,
      ``Simplex.ratio_prism,
      ``Simplex.ratio_cone,
      ``Uniform.edge_lower,
      ``Uniform.beats_classical,
      ``Uniform.shared_wins,
      ``Uniform.parallelotope,
      ``Uniform.four,
      ``Uniform.lift_bound,
      ``Uniform.five_prism_cone,
      ``Uniform.centroid_mem,
      ``Uniform.exists_frame,
      ``Uniform.Frame.witnesses,
      ``Uniform.ratio_bound,
      ``Uniform.ratio_of_finite,
      ``Uniform.Hull.comparison,
      ``Uniform.finite_hull,
      ``Uniform.unrestricted,
      ``Uniform.enclosing_simplex,
      ``Uniform.supremum_bound,
      ``Uniform.large_determinant,
      ``Uniform.width_enclosure,
      ``Uniform.polar_enclosure,
      ``Uniform.general_polar_bound,
      ``Uniform.symmetric_polar_bound,
      ``FiveSections.root_exists,
      ``FiveSections.optimal,
      ``FiveSections.ratio_bound,
      ``CommonSections.improved,
      ``CommonSections.ratio_bound,
      ``Sections.exists_frame,
      ``Sections.Frame.section_row,
      ``Sections.Frame.data,
      ``Sections.Frame.projected_lower,
      ``Sections.ratio_bound_of_comparison,
      ``Sections.parallel,
      ``Sections.Layer.lower,
      ``Sections.Frame.compare,
      ``Sections.ratio_bound,
      ``Sections.enclosing_simplex_four] do
    let axioms ← Lean.collectAxioms thm
    for ax in axioms do
      unless allowed.contains ax do
        throwError "Unexpected axiom {ax} in {thm}"

#print axioms EnclosingTetrahedron.enclosing_tetrahedron_bound_joint_stars
#print axioms EnclosingTetrahedron.enclosing_tetrahedron_bound_gap_stars
#print axioms EnclosingTetrahedron.enclosing_tetrahedron_bound_six
#print axioms EnclosingTetrahedron.enclosing_tetrahedron_bound_gap_product
#print axioms EnclosingTetrahedron.enclosing_tetrahedron_bound_sharper
#print axioms EnclosingTetrahedron.enclosing_tetrahedron_bound
#print axioms EnclosingTetrahedron.unitCube_minEnclosingVol
#print axioms EnclosingTetrahedron.Simplex.minimum_eq_hull_inf
#print axioms EnclosingTetrahedron.Simplex.parallelotope_four
#print axioms EnclosingTetrahedron.Simplex.ratio_prism
#print axioms EnclosingTetrahedron.Simplex.ratio_cone
#print axioms EnclosingTetrahedron.Uniform.centroid_mem
#print axioms EnclosingTetrahedron.Uniform.Frame.witnesses
#print axioms EnclosingTetrahedron.Uniform.ratio_of_finite
#print axioms EnclosingTetrahedron.Uniform.Hull.comparison
#print axioms EnclosingTetrahedron.Uniform.finite_hull
#print axioms EnclosingTetrahedron.Uniform.unrestricted
#print axioms EnclosingTetrahedron.Uniform.enclosing_simplex
#print axioms EnclosingTetrahedron.Uniform.supremum_bound
#print axioms EnclosingTetrahedron.Uniform.parallelotope
#print axioms EnclosingTetrahedron.Uniform.shared_wins
#print axioms EnclosingTetrahedron.Uniform.large_determinant
#print axioms EnclosingTetrahedron.Uniform.general_polar_bound
#print axioms EnclosingTetrahedron.Uniform.symmetric_polar_bound
#print axioms EnclosingTetrahedron.FiveSections.optimal
#print axioms EnclosingTetrahedron.CommonSections.ratio_bound
#print axioms EnclosingTetrahedron.Sections.Frame.projected_lower
#print axioms EnclosingTetrahedron.Sections.ratio_bound_of_comparison
#print axioms EnclosingTetrahedron.Sections.ratio_bound
#print axioms EnclosingTetrahedron.Sections.enclosing_simplex_four
