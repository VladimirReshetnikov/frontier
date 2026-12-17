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
      ``t58_of_normalized, ``T57.reserve_of_partition104, ``T57.cubic_target] do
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
