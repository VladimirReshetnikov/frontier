import EnclosingTetrahedron.EdgeCut

/-!
# Grouping the mixed area of a tetrahedron along its normal arcs

For each normal `u`, put `cᵢ = (hP(u) - ⟪u, vertP i⟫) / 4`. These nonnegative
coordinates give `u = ∑ cᵢ • (-vertP i)`. At most two are positive at any
atom of the mixed area measure of `P` and `Q` with nonzero weight.

We measure one arc at a time using the truncation `zⱼ + t zᵢ ≥ t`, where
`z` denotes barycentric coordinates. The support loss is `4 min(cᵢ, t cⱼ)`.
For small positive `t`, its weighted sum divided by `4 t` recovers the
`j` component on the open arc `ij`. Symmetry of the mixed volume lets us
evaluate this sum using the five normals of `P + epCut i j t`. No ordering
of the edges of a projected polygon is required.

Finally, the two components of each arc use the same supporting point of
the enclosing body. Thickening by `ε • P` and then perturbing the selected
points removes the full-dimensionality and strict-gap assumptions.
-/

open MeasureTheory Filter Topology Set
open scoped RealInnerProductSpace Pointwise

namespace EnclosingTetrahedron
noncomputable section
namespace EdgeProj

private abbrev pt := P_tet_hasHRep
private theorem pint : (interior P_tet).Nonempty := ⟨0, zero_mem_interior_P_tet⟩

private def c (u : Rd 3) (i : Fin 4) : ℝ := (supportFun P_tet u - ⟪u, vertP i⟫) / 4

private lemma c_nn (u : Rd 3) (i : Fin 4) : 0 ≤ c u i := by
  unfold c
  linarith [inner_le_supportFun P_tet_isCompact (vertP_mem_P_tet i) u]

private lemma b_nn {x : Rd 3} (hx : x ∈ P_tet) (i : Fin 4) : 0 ≤ baryP i x := by
  have hs := hx i
  rw [inner_neg_left] at hs
  unfold baryP
  linarith

private lemma b_vert (i j : Fin 4) : baryP i (vertP j) = if i = j then 1 else 0 := by
  by_cases h : i = j
  · subst j; rw [baryP, vertP_inner_self]; norm_num
  · norm_num [baryP, h, vertP_inner_ne h]

private lemma reconstruct (x : Rd 3) : ∑ i, baryP i x • vertP i = x := by
  ext k
  fin_cases k <;>
    simp only [Fin.sum_univ_four, PiLp.add_apply, PiLp.smul_apply,
      smul_eq_mul, baryP, inner_vertP_eq] <;> simp [vertP] <;> ring

private lemma eval (x u : Rd 3) :
    ⟪u,x⟫ = supportFun P_tet u - 4 * ∑ i, baryP i x * c u i := by
  calc
    _ = ⟪u, ∑ i, baryP i x • vertP i⟫ := by rw [reconstruct]
    _ = ∑ i, baryP i x * (supportFun P_tet u - 4 * c u i) := by
      rw [inner_sum]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [inner_smul_right]
      unfold c
      ring
    _ = _ := by
      simp only [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul, sum_baryP, one_mul,
        mul_left_comm (baryP _ x) 4, ← Finset.mul_sum]

private lemma c_eval (x u : Rd 3) :
    ∑ i, c u i * ⟪-vertP i, x⟫ = ⟪u,x⟫ := by
  have s : ∑ i, c u i = supportFun P_tet u := by
    simp only [c, ← Finset.sum_div, Finset.sum_sub_distrib, ← inner_sum, sum_vertP,
      inner_zero_right, Finset.sum_const, Finset.card_univ, Fintype.card_fin]
    norm_num
  rw [eval x u, Finset.mul_sum]
  conv_rhs => lhs; rw [← s]
  rw [← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [inner_neg_left]
  unfold baryP
  ring

private lemma only_vertex {i : Fin 4} {x : Rd 3}
    (h : ∀ j, j ≠ i → baryP j x = 0) : x = vertP i := by
  have h1 := sum_baryP x
  rw [Finset.sum_eq_single i (fun j _ hj => h j hj) (by simp)] at h1
  calc
    _ = ∑ j, baryP j x • vertP j := (reconstruct x).symm
    _ = _ := by
      rw [Finset.sum_eq_single i _ (by simp), h1, one_smul]
      intro j _ hj
      rw [h j hj, zero_smul]

private lemma v2_zero {A : Set (Rd 3)} (hA : HasHRep A) (B : Set (Rd 2))
    {u : Rd 3} (hu : ‖u‖ = 1) (x : Rd 3)
    (h : ∀ p ∈ A, ⟪u,p⟫ = supportFun A u → p = x) :
    V2 (faceSlice A u hu) B = 0 := by
  let y := (sliceEquiv u hu x).2
  have hs : faceSlice A u hu = {y} := by
    have hne := (hA.faceSlice hu).nonempty
    have hsub : faceSlice A u hu ⊆ {y} := by
      intro a ha
      have hh := h _ ha (sliceEquiv_symm_inner hu _ _)
      have h' := congrArg (fun p => (sliceEquiv u hu p).2) hh
      simpa [y] using h'
    obtain ⟨z, hz⟩ := hne
    have he : z = y := hsub hz
    exact Subset.antisymm hsub (Set.singleton_subset_iff.mpr (he ▸ hz))
  have hs' : {y} + B = y +ᵥ B := Set.singleton_add
  rw [hs, V2, hs', measure_vadd, measure_singleton]
  simp

private lemma no_three (u : Rd 3) (hu : ‖u‖ = 1) (B : Set (Rd 2))
    (h : V2 (faceSlice P_tet u hu) B ≠ 0) {i j k : Fin 4}
    (hi : 0 < c u i) (hj : 0 < c u j) (hk : 0 < c u k)
    (hij : i ≠ j) (hik : i ≠ k) : j = k := by
  classical
  by_contra hjk
  let S : Finset (Fin 4) := {i,j,k}
  have hcard : (Finset.univ \ S).card = 1 := by
    rw [Finset.card_sdiff_of_subset (Finset.subset_univ _)]
    simp [S, hij, hik, hjk]
  obtain ⟨l,hl⟩ := Finset.card_eq_one.mp hcard
  apply h
  apply v2_zero pt B hu (vertP l)
  intro x hx he
  have he' : ∑ a, baryP a x * c u a = 0 := by linarith [eval x u]
  have hz := (Finset.sum_eq_zero_iff_of_nonneg
    (fun a _ => mul_nonneg (b_nn hx a) (c_nn u a))).mp he'
  apply only_vertex
  intro a ha
  have hm : a ∈ S := by
    by_contra hn
    have : a ∈ Finset.univ \ S := Finset.mem_sdiff.mpr ⟨Finset.mem_univ _, hn⟩
    simp [hl, ha] at this
  have hp : 0 < c u a := by
    simp [S] at hm
    rcases hm with rfl | rfl | rfl <;> assumption
  exact (mul_eq_zero.mp (hz a (Finset.mem_univ _))).resolve_right hp.ne'


private def wt {D : Set (Rd 3)} {U : Finset (Rd 3)}
    (h : IsHPolytope U (P_tet + D)) (u : ↥U) : ℝ :=
  V2 (faceSlice P_tet u.val (h.2.2.1 _ u.property))
     (faceSlice D u.val (h.2.2.1 _ u.property))

private lemma wt_nn {D : Set (Rd 3)} {U : Finset (Rd 3)} (hD : HasHRep D)
    (h : IsHPolytope U (P_tet + D)) (u : ↥U) : 0 ≤ wt h u :=
  V2_nonneg (pt.faceSlice _) (hD.faceSlice _)

private lemma mix {D A : Set (Rd 3)} {U : Finset (Rd 3)} (hD : HasHRep D)
    (d : (interior D).Nonempty) (h : IsHPolytope U (P_tet + D))
    (hA : HasHRep A) (a : (interior A).Nonempty) :
    ∑ u : ↥U, supportFun A u.val * wt h u = 3 * V3 P_tet D A :=
  (V3_eq_sum_V2 pt hD hA pint d a h).symm

private lemma mix_coef {D : Set (Rd 3)} {U : Finset (Rd 3)} (hD : HasHRep D)
    (d : (interior D).Nonempty) (h : IsHPolytope U (P_tet + D))
    (hl : L_param D = 1) (i : Fin 4) :
    ∑ u : ↥U, c u.val i * wt h u = 2 := by
  have hp := mix hD d h pt pint
  have hs : (interior (vertP i +ᵥ P_tet)).Nonempty := by
    rw [interior_vadd]
    exact pint.vadd_set
  have hv := mix hD d h (show HasHRep (vertP i +ᵥ P_tet) from
    ⟨_, P_tet_isHPolytope.vadd _⟩) hs
  simp only [supportFun_vadd P_tet_isCompact pt.nonempty, add_mul,
    Finset.sum_add_distrib, V3_vadd_3] at hv
  rw [V3_comm_23, V3_P_P_eq hD d, hl] at hp hv
  simp only [c, div_mul_eq_mul_div, sub_mul, Finset.sum_sub_distrib, ← Finset.sum_div]
  linarith

private lemma cone_support (i j : Fin 4) {t : ℝ} (ht : 0 ≤ t) :
    supportFun P_tet (-vertP j + t • (-vertP i)) = 1 + t := by
  have h : ∃ k : Fin 4, k ≠ j ∧ k ≠ i := by
    exact (by decide : ∀ i j : Fin 4, ∃ k : Fin 4, k ≠ j ∧ k ≠ i) i j
  obtain ⟨k, hkj, hki⟩ := h
  apply le_antisymm
  · rw [supportFun_le_iff pt.isCompact pt.nonempty]
    intro x hx
    rw [inner_add_left, real_inner_smul_left]
    nlinarith [hx j, hx i]
  · have hm := inner_le_supportFun pt.isCompact (vertP_mem_P_tet k)
      (-vertP j + t • (-vertP i))
    rw [inner_add_left, real_inner_smul_left, inner_neg_left, inner_neg_left,
        vertP_inner_ne hkj.symm, vertP_inner_ne hki.symm] at hm
    linarith

private lemma coef_ray {s : ℝ} (hs : 0 < s) (i k : Fin 4) :
    c (s • (-vertP i)) k = if k = i then s else 0 := by
  unfold c
  rw [supportFun_smul_dir pt.isCompact pt.nonempty hs.le,
    P_tet_supportFun_neg_vertP, real_inner_smul_left, inner_neg_left]
  by_cases e : k = i
  · subst k; rw [vertP_inner_self, ite_eq_left rfl]; ring
  · rw [vertP_inner_ne (Ne.symm e), ite_eq_right e]; ring

private lemma coef_cone {s t : ℝ} (hs : 0 < s) (ht : 0 ≤ t) (i j k : Fin 4) :
    c (s • (-vertP j + t • (-vertP i))) k =
      (if k = j then s else 0) + (if k = i then s*t else 0) := by
  unfold c
  rw [supportFun_smul_dir pt.isCompact pt.nonempty hs.le, cone_support i j ht,
    real_inner_smul_left, inner_add_left, real_inner_smul_left, inner_neg_left, inner_neg_left]
  have e (a : Fin 4) : ⟪vertP a, vertP k⟫ = if k = a then 3 else -1 := by
    by_cases h : k = a
    · subst a; rw [vertP_inner_self, ite_eq_left rfl]
    · rw [vertP_inner_ne (Ne.symm h), ite_eq_right h]
  rw [e, e]
  split_ifs <;> ring


private lemma cut_mem_iff {i j : Fin 4} {t : ℝ} (x : Rd 3) :
    x ∈ epCut i j t ↔ x ∈ P_tet ∧ t ≤ baryP j x + t * baryP i x := by
  simp only [epCut, Set.mem_inter_iff, Set.mem_ofPred_eq, baryP, inner_add_left,
    real_inner_smul_left, inner_neg_left]
  exact and_congr_right fun _ => by constructor <;> intro h <;> linarith

private lemma cut_vtx {i j : Fin 4} (hij : i ≠ j) {t : ℝ} (h : t < 1 / 4) :
    vertP i ∈ epCut i j t ∧ vertP j ∈ epCut i j t := by
  simp only [cut_mem_iff, vertP_mem_P_tet, b_vert, ite_eq_right hij, ite_eq_right hij.symm, ite_true,
    true_and]
  constructor <;> linarith

private lemma cut_support {i j : Fin 4} (hij : i ≠ j) {t : ℝ} (ht : 0 < t)
    (ht' : t < 1 / 4) (k : Fin 4) : supportFun (epCut i j t) (-vertP k) = 1 := by
  have hd := epCut_rep hij ht ht'
  obtain ⟨vi, vj⟩ := cut_vtx hij ht'
  apply le_antisymm
  · rw [← P_tet_supportFun_neg_vertP k]
    exact supportFun_mono pt.isCompact hd.nonempty Set.inter_subset_left _
  · by_cases h : k = i
    · subst k
      simpa [inner_neg_left, vertP_inner_ne hij] using
        inner_le_supportFun hd.isCompact vj (-vertP i)
    · simpa [inner_neg_left, vertP_inner_ne h] using
        inner_le_supportFun hd.isCompact vi (-vertP k)

private lemma cut_peak {i j : Fin 4} (hij : i ≠ j) {t : ℝ} (ht : 0 < t)
    (ht' : t < 1 / 4) {s : ℝ} (hs : 0 < s) {x : Rd 3} (hx : x ∈ epCut i j t)
    (he : ⟪s • (-vertP j), x⟫ = supportFun (epCut i j t) (s • (-vertP j))) :
    x = vertP i := by
  have hd := epCut_rep hij ht ht'
  rw [supportFun_smul_dir hd.isCompact hd.nonempty hs.le, cut_support hij ht ht',
      real_inner_smul_left, inner_neg_left] at he
  have h0 : baryP j x = 0 := by
    have := mul_left_cancel₀ hs.ne' he
    unfold baryP
    linarith
  obtain ⟨hp,hb⟩ := (cut_mem_iff x).mp hx
  rw [h0] at hb
  have h1 : 1 ≤ baryP i x := by nlinarith
  apply only_vertex
  intro a ha
  have hsum : baryP i x + baryP a x ≤ 1 := by
    rw [← sum_baryP x, ← Finset.sum_pair (f := fun k => baryP k x) ha.symm]
    exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _)
      (fun k _ _ => b_nn hp k)
  linarith [b_nn hp a]

/-- On a normal arc the missing support is exactly the smaller of the two
scaled coordinates. The formula also holds at all the other directions. -/
private lemma cut_deficit {i j : Fin 4} (hij : i ≠ j) {t : ℝ} (ht : 0 < t)
    (ht' : t < 1 / 4) (u : Rd 3) :
    supportFun P_tet u - supportFun (epCut i j t) u = 4 * min (c u i) (t * c u j) := by
  have hd := epCut_rep hij ht ht'
  obtain ⟨vi, vj⟩ := cut_vtx hij ht'
  apply le_antisymm
  · rw [mul_min_of_nonneg _ _ (by norm_num : (0 : ℝ) ≤ 4)]
    refine le_min ?_ ?_
    · unfold c
      linarith [inner_le_supportFun hd.isCompact vi u]
    obtain ⟨x,hx,he⟩ := supportFun_attained pt.isCompact pt.nonempty u
    have hy : (1-t) • x + t • vertP j ∈ epCut i j t := by
      rw [cut_mem_iff]
      have hp := pt.convex hx (vertP_mem_P_tet j) (by linarith : 0 ≤ 1-t) ht.le (by ring)
      refine ⟨hp, ?_⟩
      suffices t ≤ baryP j ((1-t) • x + t • vertP j) from
        this.trans (le_add_of_nonneg_right (mul_nonneg ht.le (b_nn hp i)))
      simp only [baryP, inner_add_right, inner_smul_right, vertP_inner_self]
      have hj := hx j
      rw [inner_neg_left] at hj
      nlinarith
    have hw := inner_le_supportFun hd.isCompact hy u
    rw [inner_add_right, inner_smul_right, inner_smul_right, he] at hw
    unfold c
    linarith
  · obtain ⟨x,hx,he⟩ := supportFun_attained hd.isCompact hd.nonempty u
    obtain ⟨hp,hb⟩ := (cut_mem_iff x).mp hx
    have hpair : baryP i x * c u i + baryP j x * c u j ≤
        ∑ k, baryP k x * c u k := by
      rw [← Finset.sum_pair (f := fun k => baryP k x * c u k) hij]
      exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _)
        (fun k _ _ => mul_nonneg (b_nn hp k) (c_nn u k))
    have h1 : 0 ≤ 1 - baryP i x := by
      have hl := inner_le_supportFun pt.isCompact hp (vertP i)
      rw [P_tet_supportFun_vertP] at hl
      unfold baryP
      linarith
    have hm := min_le_left (c u i) (t * c u j)
    have hn := min_le_right (c u i) (t * c u j)
    have hpj := mul_le_mul_of_nonneg_right hb (c_nn u j)
    linarith [eval x u, mul_le_mul_of_nonneg_left hm (b_nn hp i),
      mul_le_mul_of_nonneg_left hn h1]


/-- Exact value of the mixed volume tested against the cut. At the four
active rays the support of Q is a linear expression in four height data.
The fifth ray has zero weight since its cut face is a point. -/
private lemma cut_mix {Q : Set (Rd 3)} (hQ : HasHRep Q)
    (qint : (interior Q).Nonempty) {i j : Fin 4} (hij : i ≠ j)
    {t : ℝ} (ht : 0 < t) (ht' : t < 1/4) (g : ℝ)
    (hq : supportFun Q (-vertP j + t • (-vertP i)) =
      supportFun Q (-vertP j) + t * (supportFun Q (-vertP i) - 4 * g)) :
    3 * V3 P_tet Q (epCut i j t) = 8 * (L_param Q - t * g) := by
  have hd := epCut_rep hij ht ht'
  have di := epCut_int hij ht ht'
  obtain ⟨U, h, hU⟩ := epCut_sum hij ht ht'
  have hl : L_param (epCut i j t) = 1 := by
    simp [L_param, cut_support hij ht ht']
  let a : Fin 4 → ℝ := fun k =>
    supportFun Q (-vertP k) - (if k = j then 4*t*g else 0)
  rw [V3_comm_23, ← mix hd di h hQ qint]
  calc
    _ = ∑ u : ↥U, ∑ k, a k * (c u.val k * wt h u) := by
      refine Finset.sum_congr rfl fun u _ => ?_
      simp only [← mul_assoc, ← Finset.sum_mul]
      obtain ⟨s, hs, hu⟩ := hU u.val u.property
      rcases hu with ⟨k,hk⟩|hk
      · by_cases e : k = j
        · subst k
          have hz : wt h u = 0 := by
            unfold wt
            rw [V2_comm]
            refine v2_zero hd _ _ (vertP i) ?_
            intro x hx he
            rw [hk] at he
            exact cut_peak hij ht ht' hs hx he
          rw [hz, mul_zero, mul_zero]
        · congr 1
          rw [hk, supportFun_smul_dir hQ.isCompact hQ.nonempty hs.le]
          simp only [coef_ray hs, mul_ite, mul_zero, Finset.sum_ite_eq',
            Finset.mem_univ, ite_true, a, ite_eq_right e]
          ring
      · congr 1
        rw [hk, supportFun_smul_dir hQ.isCompact hQ.nonempty hs.le, hq]
        simp only [coef_cone hs ht.le, mul_add, mul_ite, mul_zero, Finset.sum_add_distrib,
          Finset.sum_ite_eq', Finset.mem_univ, ite_true, a, ite_eq_right hij]
        ring
    _ = _ := by
      rw [Finset.sum_comm]
      simp only [← Finset.mul_sum, mix_coef hd di h hl, ← Finset.sum_mul]
      simp [a, L_param, Finset.sum_sub_distrib]
      ring

private def comp (u : Rd 3) (i j : Fin 4) : ℝ :=
  if i ≠ j ∧ 0 < c u i then c u j else 0

private lemma small_cut {i j : Fin 4} (hij : i ≠ j) (u : Rd 3) :
    ∀ᶠ t : ℝ in 𝓝[>] 0, min (c u i) (t * c u j) = t * comp u i j := by
  by_cases hi : 0 < c u i
  · have e : ∀ᶠ t : ℝ in 𝓝 0, t * c u j < c u i :=
      (continuous_id.mul continuous_const).continuousAt.eventually
        (gt_mem_nhds (by simpa using hi))
    filter_upwards [e.filter_mono nhdsWithin_le_nhds] with t ht
    rw [min_eq_right ht.le, comp, ite_eq_left ⟨hij,hi⟩]
  · have he := le_antisymm (le_of_not_gt hi) (c_nn u i)
    filter_upwards [self_mem_nhdsWithin] with t (ht : 0 < t)
    rw [comp, ite_eq_right (fun h => hi h.2), he, mul_zero,
      min_eq_left (mul_nonneg ht.le (c_nn _ _))]

private lemma comp_sum {Q : Set (Rd 3)} (hQ : HasHRep Q)
    (qint : (interior Q).Nonempty) {U : Finset (Rd 3)} (h : IsHPolytope U (P_tet + Q))
    {i j : Fin 4} (hij : i ≠ j) (g : ℝ)
    (hg : ∀ᶠ t : ℝ in 𝓝[>] 0, supportFun Q (-vertP j + t • (-vertP i)) =
      supportFun Q (-vertP j) + t * (supportFun Q (-vertP i) - 4 * g)) :
    ∑ u : ↥U, comp u.val i j * wt h u = 2*g := by
  have e : ∀ᶠ t : ℝ in 𝓝[>] 0, ∀ u : ↥U,
      min (c u.val i) (t * c u.val j) = t * comp u.val i j :=
    Filter.eventually_all.mpr fun u => small_cut hij u.val
  obtain ⟨t, ⟨he,hg'⟩, ht, ht'⟩ := ((e.and hg).and
    (show ∀ᶠ t : ℝ in 𝓝[>] 0, 0 < t ∧ t < 1/4 from
      (show ∀ᶠ t : ℝ in 𝓝[>] 0, 0 < t from self_mem_nhdsWithin).and
        ((show ∀ᶠ t : ℝ in 𝓝 0, t < 1/4 from gt_mem_nhds (by norm_num)).filter_mono
          nhdsWithin_le_nhds))).exists
  have hs : (4*t) * (∑ u : ↥U, comp u.val i j * wt h u) =
      3 * V3 P_tet Q P_tet - 3 * V3 P_tet Q (epCut i j t) := by
    rw [← mix hQ qint h pt pint, ← mix hQ qint h (epCut_rep hij ht ht') (epCut_int hij ht ht'),
      ← Finset.sum_sub_distrib, Finset.mul_sum]
    refine Finset.sum_congr rfl fun u _ => ?_
    rw [← sub_mul, cut_deficit hij ht ht', he u]
    ring
  rw [V3_comm_23 P_tet Q P_tet, V3_P_P_eq hQ qint, cut_mix hQ qint hij ht ht' g hg'] at hs
  apply mul_left_cancel₀ (ne_of_gt (show 0 < 4*t by positivity))
  linarith


private def gap (q : Fin 4 → Rd 3) (i j : Fin 4) : ℝ := ⟪vertP j, q i - q j⟫ / 4

private def dir (q : Fin 4 → Rd 3) (i j : Fin 4) : Rd 3 :=
  (-gap q i j / 4) • vertP i + (-gap q j i / 4) • vertP j

private lemma dir_symm (q : Fin 4 → Rd 3) (i j : Fin 4) :
    dir q i j = dir q j i := add_comm _ _

private lemma hull_support (q : Fin 4 → Rd 3) (u : Rd 3) (j : Fin 4)
    (h : ∀ k, ⟪u, q k⟫ ≤ ⟪u, q j⟫) :
    supportFun (convexHull ℝ (Set.range q)) u = ⟪u, q j⟫ := by
  have hq := hasHRep_hull4 q
  refine le_antisymm ?_ (inner_le_supportFun hq.isCompact
    (subset_convexHull ℝ _ (Set.mem_range_self j)) u)
  rw [supportFun_le_iff hq.isCompact hq.nonempty]
  suffices convexHull ℝ (Set.range q) ⊆ {x | ⟪u, x⟫ ≤ ⟪u, q j⟫} from fun _ hx => this hx
  refine convexHull_min (by rintro _ ⟨k, rfl⟩; exact h k) ?_
  intro x hx y hy a b ha hb hab
  simp only [Set.mem_ofPred_eq, inner_add_right, inner_smul_right] at hx hy ⊢
  nlinarith [mul_le_mul_of_nonneg_left hx ha, mul_le_mul_of_nonneg_left hy hb,
    congrArg (fun t => t * ⟪u,q j⟫) hab]

private lemma peak (q : Fin 4 → Rd 3) (hg : ∀ i j, i ≠ j → 0 < gap q i j)
    (i j : Fin 4) (hij : i ≠ j) : ⟪-vertP j,q i⟫ < ⟪-vertP j,q j⟫ := by
  have h := hg i j hij
  rw [gap, inner_sub_right] at h
  rw [inner_neg_left, inner_neg_left]
  linarith

/-- Thickening the hull by εP preserves the directed edge gaps. -/
private lemma hull_slope (q : Fin 4 → Rd 3) (hg : ∀ i j, i ≠ j → 0 < gap q i j)
    {ε : ℝ} (hε : 0 < ε) (i j : Fin 4) :
    let Q := convexHull ℝ (Set.range q) + ε • P_tet
    ∀ᶠ t : ℝ in 𝓝[>] 0, supportFun Q (-vertP j + t • (-vertP i)) =
      supportFun Q (-vertP j) + t * (supportFun Q (-vertP i) - 4 * gap q j i) := by
  have hh := hasHRep_hull4 q
  have hp := pt.smul hε
  have at_ray (a : Fin 4) : supportFun (convexHull ℝ (Set.range q)) (-vertP a) =
      ⟪-vertP a,q a⟫ := by
    apply hull_support
    intro k
    by_cases e : k = a
    · subst k; exact le_rfl
    exact (peak q hg k a e).le
  have ev : ∀ᶠ t : ℝ in 𝓝 0, ∀ k,
      ⟪-vertP j + t • (-vertP i), q k⟫ ≤ ⟪-vertP j + t • (-vertP i), q j⟫ := by
    refine Filter.eventually_all.mpr fun k => ?_
    by_cases e : k = j
    · subst k; exact Eventually.of_forall fun _ => le_rfl
    let f := fun (k : Fin 4) (t : ℝ) => ⟪-vertP j + t • (-vertP i), q k⟫
    have cf (a : Fin 4) : ContinuousAt (f a) 0 := by unfold f; fun_prop
    have hl : f k 0 < f j 0 := by simpa [f] using peak q hg k j e
    exact ((cf k).eventually_lt (cf j) hl).mono fun _ h => h.le
  dsimp only
  filter_upwards [ev.filter_mono nhdsWithin_le_nhds, self_mem_nhdsWithin] with t he (ht : 0 < t)
  simp only [supportFun_add hh.isCompact hh.nonempty hp.isCompact hp.nonempty,
    supportFun_smul pt.isCompact pt.nonempty hε.le, at_ray, hull_support q _ j he,
    P_tet_supportFun_neg_vertP, cone_support i j ht.le, gap, inner_add_left,
    real_inner_smul_left, inner_neg_left, inner_sub_right]
  ring


private lemma sum_pair {u : Rd 3} {i j : Fin 4} (hij : i ≠ j)
    (rest : ∀ k, k ≠ i → k ≠ j → c u k = 0)
    (f : Fin 4 → ℝ) (hf : ∀ a, c u a = 0 → f a = 0) :
    ∑ a, f a = f i + f j := by
  rw [← Finset.sum_pair hij]
  symm
  apply Finset.sum_subset (Finset.subset_univ _)
  intro k _ hk
  simp only [Finset.mem_insert, Finset.mem_singleton, not_or] at hk
  exact hf k (rest k hk.1 hk.2)

/-- If a normal carries nonzero mixed weight, at most two of its
coefficients are positive. For a pair, both directed components can
therefore use a single support point of K. -/
private lemma pointwise {Q K : Set (Rd 3)} (hK : HasHRep K) (hPK : P_tet ⊆ K)
    {U : Finset (Rd 3)} (h : IsHPolytope U (P_tet + Q)) (u : ↥U) (hw : wt h u ≠ 0)
    (X : Fin 4 → Fin 4 → Rd 3) (hX : ∀ i j, X i j ∈ K) (hs : ∀ i j, X i j = X j i) :
    ∑ i, ∑ j, comp u.val i j * ⟪-vertP j, X i j⟫ ≤ supportFun K u.val := by
  by_cases e : ∃ i j, i ≠ j ∧ 0 < c u.val i ∧ 0 < c u.val j
  · obtain ⟨i, j, hij, hi, hj⟩ := e
    have rest (k : Fin 4) (hki : k ≠ i) (hkj : k ≠ j) : c u.val k = 0 := by
      apply le_antisymm _ (c_nn _ _)
      by_contra! hk
      exact hkj (no_three u.val (h.2.2.1 _ u.property)
        (faceSlice Q u.val (h.2.2.1 _ u.property)) hw hi hk hj hki.symm hij)
    refine le_trans ?_ (inner_le_supportFun hK.isCompact (hX i j) u.val)
    rw [← c_eval, sum_pair hij rest _ (fun k hk => by simp [comp, hk]),
      sum_pair hij rest _ (fun k hk => by simp [comp, hk]),
      sum_pair hij rest _ (fun k hk => by simp [comp, hk]),
      sum_pair hij rest _ (fun k hk => by simp [hk]), hs j i]
    simp [comp, hij, hij.symm, hi, hj, add_comm]
  · have hz (i j : Fin 4) : comp u.val i j = 0 := by
      unfold comp
      split
      · next he =>
        exact le_antisymm (le_of_not_gt fun hj => e ⟨i,j,he.1,he.2,hj⟩) (c_nn _ _)
      · rfl
    simpa [hz] using inner_le_supportFun hK.isCompact (hPK zero_mem_P_tet) u.val


private lemma edge_sum {K : Set (Rd 3)} (q : Fin 4 → Rd 3)
    (X : Fin 4 → Fin 4 → Rd 3)
    (hs : ∀ i j, X i j = X j i)
    (hm : ∀ i j, ⟪dir q i j, X i j⟫ = supportFun K (dir q i j)) :
    4 * (∑ i, ∑ j, supportFun K (dir q i j)) =
      ∑ i, ∑ j, 2 * gap q j i * ⟪-vertP j, X i j⟫ := by
  let f := fun i j => gap q j i * ⟪-vertP j, X i j⟫
  calc
    _ = ∑ i, ∑ j, (f i j + f j i) := by
      simp only [Finset.mul_sum]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
      rw [← hm]
      unfold f dir
      rw [hs j i, inner_add_left, real_inner_smul_left, real_inner_smul_left,
        inner_neg_left, inner_neg_left]
      ring
    _ = (∑ i, ∑ j, f i j) + (∑ j, ∑ i, f i j) := by simp only [Finset.sum_add_distrib]
    _ = _ := by
      rw [add_comm, Finset.sum_comm, ← two_mul]
      simp only [Finset.mul_sum, f, mul_assoc]

private lemma mixed_bound {K Q : Set (Rd 3)} (q : Fin 4 → Rd 3) (hK : HasHRep K)
    (hPK : P_tet ⊆ K) (hQ : HasHRep Q) (qint : (interior Q).Nonempty)
    (slopes : ∀ i j, ∀ᶠ t : ℝ in 𝓝[>] 0, supportFun Q (-vertP j + t • (-vertP i)) =
      supportFun Q (-vertP j) + t * (supportFun Q (-vertP i) - 4 * gap q j i)) :
    4 * (∑ i, ∑ j, supportFun K (dir q i j)) ≤ 3 * V3 P_tet Q K := by
  choose x hx hm using supportFun_attained hK.isCompact hK.nonempty
  let X := fun i j => x (dir q i j)
  have hs (i j : Fin 4) : X i j = X j i := congrArg x (dir_symm q i j)
  let f := fun i j => ⟪-vertP j, X i j⟫
  obtain ⟨U,h⟩ := pt.add hQ
  rw [edge_sum q X hs (fun i j => hm _), ← mix hQ qint h hK (pint.mono (interior_mono hPK))]
  calc
    _ = ∑ i, ∑ j, ∑ u : ↥U, comp u.val i j * f i j * wt h u := by
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
      by_cases hij : i = j
      · subst j; simp [gap, comp]
      simp only [mul_right_comm _ (f i j), ← Finset.sum_mul,
        comp_sum hQ qint h hij _ (slopes i j)]
      rfl
    _ = ∑ u : ↥U, (∑ i, ∑ j, comp u.val i j * f i j) * wt h u := by
      simp only [Finset.sum_mul]
      exact Finset.sum_comm_cycle
    _ ≤ _ := by
      refine Finset.sum_le_sum fun u _ => ?_
      by_cases hw : wt h u = 0
      · simp [hw]
      exact mul_le_mul_of_nonneg_right
        (pointwise hK hPK h u hw X (fun i j => hx _) hs) (wt_nn hQ h u)


private lemma poly_bound {K : Set (Rd 3)} (q : Fin 4 → Rd 3) (hK : HasHRep K)
    (hPK : P_tet ⊆ K) (hq : ∀ i, q i ∈ K) (hg : ∀ i j, i ≠ j → 0 < gap q i j) :
    ∑ i, ∑ j, supportFun K (dir q i j) ≤ 2 * (volume K).toReal / (8/3) := by
  have ki := pint.mono (interior_mono hPK)
  have hh := hasHRep_hull4 q
  have sub : convexHull ℝ (Set.range q) ⊆ K :=
    convexHull_min (Set.range_subset_iff.mpr hq) hK.convex
  have bound (ε : ℝ) (hε : 0 < ε) :
      4 * (∑ i, ∑ j, supportFun K (dir q i j)) ≤ 3 * ((1+ε) * (volume K).toReal) := by
    let Q := convexHull ℝ (Set.range q) + ε • P_tet
    have hQ : HasHRep Q := hh.add (pt.smul hε)
    have qi : (interior Q).Nonempty := by
      have subq : q 0 +ᵥ (ε • P_tet) ⊆ Q := by
        rintro _ ⟨y,hy,rfl⟩
        exact Set.add_mem_add (subset_convexHull ℝ _ (Set.mem_range_self 0)) hy
      apply Set.Nonempty.mono (interior_mono subq)
      rw [interior_vadd, interior_smul₀ hε.ne']
      exact pint.smul_set.vadd_set
    have subQ : Q ⊆ (1+ε) • K := by
      rw [hK.convex.add_smul zero_le_one hε.le, one_smul]
      rintro _ ⟨x,hx,_,⟨y,hy,rfl⟩,rfl⟩
      exact Set.add_mem_add (sub hx) (Set.smul_mem_smul_set (hPK hy))
    have he : 0 < 1+ε := by positivity
    have kei : (interior ((1+ε) • K)).Nonempty := by
      rw [interior_smul₀ he.ne']
      exact ki.smul_set
    refine (mixed_bound q hK hPK hQ qi (hull_slope q hg hε)).trans ?_
    apply mul_le_mul_of_nonneg_left _ (by norm_num)
    rw [V3_comm_23]
    refine (V3_mono_right pt hK hQ (hK.smul he) pint ki qi kei subQ).trans ?_
    rw [V3_smul_right pt hK hK pint ki ki he, V3_comm_13]
    apply mul_le_mul_of_nonneg_left _ he.le
    simpa only [V3_self hK.convex] using V3_mono_right hK hK pt hK ki ki pint ki hPK
  have limit : Tendsto (fun ε : ℝ => 3 * ((1+ε) * (volume K).toReal)) (𝓝[>] 0)
      (𝓝 (3 * ((1+0) * (volume K).toReal))) :=
    (continuousAt_const.mul ((continuousAt_const.add continuousAt_id).mul
      continuousAt_const)).tendsto.mono_left nhdsWithin_le_nhds
  have hl := ge_of_tendsto limit
    ((show ∀ᶠ t : ℝ in 𝓝[>] 0, 0 < t from self_mem_nhdsWithin).mono bound)
  linarith

end EdgeProj

open EdgeProj

/-- A mixed area bound grouped by the six unordered edges of the regular
tetrahedron. The double sum counts each edge twice. The four selected
points can lie in a lower-dimensional affine subspace. -/
theorem edge_support_sum_le (K : Set (Rd 3)) (q : Fin 4 → Rd 3)
    (hKcomp : IsCompact K) (hKconv : Convex ℝ K) (hPK : P_tet ⊆ K)
    (hq : ∀ i, q i ∈ K) (hg : ∀ i j, i ≠ j → 0 < ⟪vertP j, q i - q j⟫ / 4) :
    ∑ i, ∑ j, supportFun K ((-(⟪vertP j, q i - q j⟫ / 4) / 4) • vertP i +
      (-(⟪vertP i, q j - q i⟫ / 4) / 4) • vertP j) ≤ 2 * (volume K).toReal / (8/3) := by
  obtain ⟨U, A, ha, hsub, _, _, hvol, _⟩ :=
    exists_decreasing_hPolytopes_approx hKcomp hKconv (pt.nonempty.mono hPK)
  apply ge_of_tendsto ((tendsto_const_nhds.mul hvol).div_const (8/3))
  refine Eventually.of_forall fun n => ?_
  refine le_trans ?_ (poly_bound q ⟨U n, ha n⟩ (hPK.trans (hsub n))
    (fun i => hsub n (hq i)) hg)
  have hA : HasHRep (A n) := ⟨U n, ha n⟩
  exact Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ =>
    supportFun_mono hA.isCompact (pt.nonempty.mono hPK) (hsub n) (dir q i j)


/-- Ties at face minima are permitted. Move each selected point towards the
centroid of the corresponding face and pass to the limit, testing the
perturbed supports against fixed maximizers for the original directions. -/
theorem edge_support_sum_le_of_nonneg (K : Set (Rd 3)) (q : Fin 4 → Rd 3)
    (hKcomp : IsCompact K) (hKconv : Convex ℝ K) (hPK : P_tet ⊆ K)
    (hq : ∀ i, q i ∈ K) (hg : ∀ i j, i ≠ j → 0 ≤ ⟪vertP j, q i - q j⟫ / 4) :
    ∑ i, ∑ j, supportFun K ((-(⟪vertP j, q i - q j⟫ / 4) / 4) • vertP i +
      (-(⟪vertP i, q j - q i⟫ / 4) / 4) • vertP j) ≤ 2 * (volume K).toReal / (8/3) := by
  let m := fun i => (-1/3 : ℝ) • vertP i
  have hm (i : Fin 4) : m i ∈ K := by
    apply hPK
    intro j
    unfold m
    rw [inner_smul_right, inner_neg_left]
    by_cases h : j = i
    · subst j; rw [vertP_inner_self]; norm_num
    rw [vertP_inner_ne h]; norm_num
  let a := fun (t : ℝ) (i : Fin 4) => (1-t) • q i + t • m i
  choose X hx hX using supportFun_attained hKcomp (pt.nonempty.mono hPK)
  let f := fun (t : ℝ) => ∑ i, ∑ j, ⟪dir (a t) i j, X (dir q i j)⟫
  have hf : ContinuousAt f 0 := by
    unfold f dir EdgeProj.gap a
    fun_prop
  have eq : f 0 = ∑ i, ∑ j, supportFun K (dir q i j) := by
    have h : a 0 = q := by ext i; simp [a]
    simp only [f, h, hX]
  change (∑ i, ∑ j, supportFun K (dir q i j)) ≤ _
  rw [← eq]
  apply le_of_tendsto (hf.tendsto.mono_left (nhdsWithin_le_nhds (s := Ioi 0)))
  filter_upwards [self_mem_nhdsWithin,
    (show ∀ᶠ t : ℝ in 𝓝 0, t < 1 from gt_mem_nhds zero_lt_one).filter_mono nhdsWithin_le_nhds]
    with t (ht : 0 < t) ht'
  have ha (i : Fin 4) : a t i ∈ K :=
    hKconv (hq i) (hm i) (sub_nonneg.mpr ht'.le) ht.le (by ring)
  have hga (i j : Fin 4) (hij : i ≠ j) : 0 < ⟪vertP j, a t i - a t j⟫ / 4 := by
    have h := hg i j hij
    rw [inner_sub_right] at h
    simp only [a, m, inner_sub_right, inner_add_right, inner_smul_right,
      vertP_inner_ne hij.symm, vertP_inner_self]
    nlinarith [mul_nonneg (sub_nonneg.mpr ht'.le) h]
  refine le_trans ?_ (edge_support_sum_le K (a t) hKcomp hKconv hPK ha hga)
  exact Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ =>
    inner_le_supportFun hKcomp (hx (dir q i j)) (dir (a t) i j)

end
end EnclosingTetrahedron
