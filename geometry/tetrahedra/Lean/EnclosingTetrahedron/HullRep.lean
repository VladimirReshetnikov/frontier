import EnclosingTetrahedron.Normalization

/-!
# Finite half-space representations for the edge argument

Eliminate the three simplex coordinates, keeping the image coordinates free.
No invertibility is needed. In particular the four points may be coplanar.
-/

open Set
open scoped RealInnerProductSpace Pointwise

namespace EnclosingTetrahedron

theorem hasHRep_linear_cut {A : Set (Rd 3)} (hA : HasHRep A) (w : Rd 3) (b : ℝ)
    (hne : (A ∩ {x | ⟪w, x⟫ ≤ b}).Nonempty) : HasHRep (A ∩ {x | ⟪w, x⟫ ≤ b}) := by
  obtain ⟨U, hU⟩ := hA
  let L := U.toList.map (fun u => (u, supportFun A u))
  refine hasHRep_of_list hne (hU.2.1.subset inter_subset_left) ((w, b) :: L) ?_
  ext x
  have h : x ∈ A ↔ ∀ u ∈ U, ⟪u, x⟫ ≤ supportFun A u := Set.ext_iff.mp hU.2.2.2 x
  simp [L, h, and_comm]

theorem hasHRep_hull4 (q : Fin 4 → Rd 3) : HasHRep (convexHull ℝ (Set.range q)) := by
  let e := fun i : Fin 3 => EuclideanSpace.single i (1 : ℝ)
  let D := fun i j : Fin 3 => q j.succ i - q 0 i
  let L₀ : List (Rd 3 × (Fin 3 → ℝ) × ℝ) :=
    [(0, ![-1,0,0], 0), (0, ![0,-1,0], 0), (0, ![0,0,-1], 0), (0, ![1,1,1], 1)]
  let L₁ := (List.finRange 3).map fun i => (e i, fun j => -D i j, q 0 i)
  let L₂ := (List.finRange 3).map fun i => (-e i, D i, -q 0 i)
  obtain ⟨L, hL⟩ := fourierMotzkin_elim_fin 3 (L₀ ++ L₁ ++ L₂)
  refine hasHRep_of_list ⟨q 0, subset_convexHull ℝ _ (mem_range_self 0)⟩
    ((Set.finite_range q).isCompact_convexHull (𝕜 := ℝ)).isBounded L ?_
  ext x
  change x ∈ convexHull ℝ (Set.range q) ↔ ∀ p ∈ L, ⟪p.1, x⟫ ≤ p.2
  rw [← hL x, convexHull_fin4_eq_vadd_image]
  have hzero (y : Fin 3 → ℝ) :
      (∀ p ∈ L₀, ⟪p.1, x⟫ + ∑ j, p.2.1 j * y j ≤ p.2.2) ↔
        WithLp.toLp 2 y ∈ stdSimplex3 := by
    simp [L₀, Fin.sum_univ_three, stdSimplex3, add_assoc]
  have hcoord (y : Fin 3 → ℝ) :
      (∀ p ∈ L₀ ++ L₁ ++ L₂, ⟪p.1, x⟫ + ∑ j, p.2.1 j * y j ≤ p.2.2) ↔
        WithLp.toLp 2 y ∈ stdSimplex3 ∧ q 0 + tetEdgeMap q (WithLp.toLp 2 y) = x := by
    simp only [List.forall_mem_append, hzero, L₁, L₂, List.forall_mem_map, List.mem_finRange,
      forall_true_left, e, EuclideanSpace.inner_single_left, RCLike.conj_to_real, one_mul,
      inner_neg_left, neg_mul, Finset.sum_neg_distrib]
    constructor
    · rintro ⟨⟨hy, hu⟩, hl⟩
      refine ⟨hy, ?_⟩
      ext i
      rw [PiLp.add_apply, tetEdgeMap_apply]
      change q 0 i + ∑ j, D i j * y j = x i
      linarith [hu i, hl i]
    · rintro ⟨hy, rfl⟩
      refine ⟨⟨hy, ?_⟩, ?_⟩ <;> intro i <;>
        rw [PiLp.add_apply, tetEdgeMap_apply] <;> simp [D]
  simp_rw [hcoord]
  constructor
  · rintro ⟨_, ⟨y, hy, rfl⟩, rfl⟩
    exact ⟨y.ofLp, hy, rfl⟩
  · rintro ⟨y, hy, rfl⟩
    exact ⟨_, ⟨_, hy, rfl⟩, rfl⟩

end EnclosingTetrahedron
