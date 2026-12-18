import EnclosingTetrahedron.UniformSupport
import Mathlib.Analysis.LocallyConvex.Separation

open Finset Matrix
noncomputable section
namespace EnclosingTetrahedron.Uniform
/-!
# Facet centroid contact in every dimension

A separating functional at a missing centroid permits a simultaneous
diagonal perturbation of the other facets with positive first variation.
The argument uses only the determinant formulation of optimality.
-/
open Filter Topology
variable {d : ℕ} {Y : Set (Pt (d+1))}

def centroid (i : Idx d) : Pt (d+1) := fun j => if j = i then 0 else 1

private theorem variation (hd : 0 < d) (ho : Optimal Y)
    (hn : ∀ x ∈ Y, ∀ j, 0 ≤ x j) (hs : ∀ x ∈ Y, ∑ i, x i = d)
    (σ : Perm (Idx d)) (c : Pt (d+1)) (hc : ∀ x ∈ Y, ∑ i, c i * x i ≤ 0) :
    ∑ i : Fin d, c (σ i.succ) ≤ 0 := by
  let f := fun (i : Idx d) (t : ℝ) => 1 + t * c i
  have hder : HasDerivAt (fun t => ∏ i : Fin d, f (σ i.succ) t)
      (∑ i : Fin d, c (σ i.succ)) 0 := by
    have hh (i : Fin d) (_ : i ∈ univ) :
        HasDerivAt (f (σ i.succ)) (c (σ i.succ)) 0 := by
      simpa [f] using (((hasDerivAt_id' (0:ℝ)).mul_const (c (σ i.succ))).const_add 1)
    simpa [f] using HasDerivAt.fun_finsetProd hh
  have he : ∀ᶠ t in 𝓝[>] (0:ℝ), ∀ i, 0 < f i t := by
    rw [eventually_all]
    intro i
    have h : Continuous (f i) := by unfold f; fun_prop
    exact (h.continuousWithinAt (x := 0) (s := Set.Ioi 0)).eventually
      (lt_mem_nhds (by simp [f] : 0 < f i 0))
  apply le_of_tendsto hder.tendsto_slope_zero_right
  filter_upwards [self_mem_nhdsWithin,he] with t ht hf
  have ht' : 0 < t := ht
  let A := diagonal fun i : Fin d => f (σ i.succ) t
  have hu := ho σ (-A) 0 d (by positivity) (by
    intro x hx
    dsimp only
    have e (i : Fin d) : slack (-A) 0 (fun j => x (σ j.succ)) i =
        f (σ i.succ) t * x (σ i.succ) := by
      simp [slack,A,Matrix.diagonal_apply,ite_mul]
    simp_rw [e]
    have hnon (i) := mul_nonneg (hf i).le (hn x hx i)
    refine ⟨fun _ => hnon _,?_⟩
    have h := Equiv.sum_comp σ (fun i => f i t * x i)
    rw [Fin.sum_univ_succ] at h
    apply (le_add_of_nonneg_left (hnon (σ 0))).trans
    rw [h]
    simp only [f,add_mul,one_mul,mul_assoc,sum_add_distrib,← mul_sum,hs x hx]
    exact add_le_of_nonpos_right (mul_nonpos_of_nonneg_of_nonpos ht'.le (hc x hx)))
  rw [det_neg,abs_mul,abs_pow,abs_neg,abs_one,one_pow,one_mul,div_self (by positivity),
    one_pow,det_diagonal] at hu
  rw [zero_add,smul_eq_mul]
  apply mul_nonpos_of_nonneg_of_nonpos (inv_nonneg.mpr ht'.le)
  apply sub_nonpos.mpr
  simpa [f] using (le_abs_self _).trans hu

theorem centroid_mem (hd : 0 < d) (hk : IsCompact Y) (hc : Convex ℝ Y) (ho : Optimal Y)
    (hn : ∀ x ∈ Y, ∀ j, 0 ≤ x j) (hs : ∀ x ∈ Y, ∑ i, x i = d)
    (i : Idx d) : centroid i ∈ Y := by
  by_contra h
  obtain ⟨f,u,h₁,h₂⟩ := geometric_hahn_banach_closed_point hc hk.isClosed h
  let c := fun j : Idx d => f (Pi.single j 1) - u/d
  have he (x : Pt (d+1)) (hx : ∑ j, x j = d) :
      ∑ j, c j * x j = f x - u := by
    have he' : (∑ j, (x j) • (Pi.single j 1 : Pt (d+1))) = x := by
      ext k
      simp [Finset.sum_apply,Pi.single_apply,mul_ite]
    have hfx := congrArg f he'
    simp only [map_sum,map_smul,smul_eq_mul] at hfx
    simp only [c,sub_mul,sum_sub_distrib,← mul_sum,hx,
      div_mul_cancel₀ _ (by positivity : (d:ℝ) ≠ 0)]
    rw [← hfx]
    exact congrArg (· - u) (sum_congr rfl fun j _ => mul_comm _ _)
  let σ := Equiv.swap (0 : Idx d) i
  have hv := variation hd ho hn hs σ c (by
    intro x hx
    rw [he x (hs x hx)]
    exact sub_nonpos.mpr (h₁ x hx).le)
  have hz : σ 0 = i := Equiv.swap_apply_left _ _
  have hj (j : Fin d) : σ j.succ ≠ i :=
    hz ▸ σ.injective.ne (Fin.succ_ne_zero j)
  have ht : ∑ j, centroid i j = d := by
    rw [← Equiv.sum_comp σ,Fin.sum_univ_succ]
    simp [centroid,hz,hj]
  have hl := he _ ht
  rw [← Equiv.sum_comp σ,Fin.sum_univ_succ] at hl
  simp [centroid,hz,hj] at hl
  exact (not_lt_of_ge hv) (hl.symm ▸ sub_pos.mpr h₂)

end EnclosingTetrahedron.Uniform
