import EnclosingTetrahedron.MixedVolume
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Analysis.Calculus.Deriv.Pow
/-!
# Cubic facet volumes, including lower-dimensional summands

Thicken both summands by the same small cube. Interpolation at 1 and 2
expresses the middle coefficients using ordinary volumes only. Thus
passing to the limit needs no continuity theorem for mixed volumes.
-/

noncomputable section
open MeasureTheory Set Filter Topology
open scoped Pointwise
namespace EnclosingTetrahedron.Sections

def vol {d : ℕ} (A : Set (Rd d)) : ℝ := (volume A).toReal

private def thick (K : Set (Rd 3)) (n : ℕ) :=
  K + (1 / ((n:ℝ)+1)) • unitCube 3

private lemma thick_H {K : Set (Rd 3)} (hk : HasHRep K) (n : ℕ) :
    HasHRep (thick K n) ∧ (interior (thick K n)).Nonempty := by
  have h : 0 < 1 / ((n:ℝ)+1) := by positivity
  refine ⟨hk.add ((unitCube_hasHRep 3).smul h),?_⟩
  rw [thick, add_comm]
  exact add_nonempty_interior
    (smul_nonempty_interior ⟨0,zero_mem_interior_unitCube 3⟩ h) hk.nonempty

private lemma thick_limit {K L : Set (Rd 3)} (hk : HasHRep K) (hl : HasHRep L)
    (t : ℝ) (ht : 0 ≤ t) :
    Tendsto (fun n => vol (thick K n + t • thick L n)) atTop (𝓝 (vol (K+t • L))) := by
  have eq (n : ℕ) : thick K n + t • thick L n =
      (K+t • L) + ((1+t) / ((n:ℝ)+1)) • unitCube 3 := by
    let e := 1/((n:ℝ)+1)
    have h : 0 ≤ e := by unfold e; positivity
    have hs : t • (L + e • unitCube 3) = t • L + (t*e) • unitCube 3 := by
      ext x
      constructor
      · rintro ⟨_,⟨a,ha,_,⟨b,hb,rfl⟩,rfl⟩,rfl⟩
        exact ⟨_,⟨a,ha,rfl⟩,_,⟨b,hb,rfl⟩,by dsimp only; rw [smul_add,smul_smul]⟩
      · rintro ⟨_,⟨a,ha,rfl⟩,_,⟨b,hb,rfl⟩,rfl⟩
        exact ⟨_,⟨a,ha,_,⟨b,hb,rfl⟩,rfl⟩,by dsimp only; rw [smul_add,smul_smul]⟩
    unfold thick
    rw [hs,add_add_add_comm,← (unitCube_convex 3).add_smul h (mul_nonneg ht h)]
    rw [show e + t*e = (1+t)/((n:ℝ)+1) by unfold e; ring]
  simp_rw [eq]
  exact tendsto_volume_add_eps_unitCube
    (hk.isCompact.add (hl.isCompact.image (continuous_const_smul t))) (by positivity)

private lemma full_cubic {K L : Set (Rd 3)} (hk : HasHRep K) (hl : HasHRep L)
    (ik : (interior K).Nonempty) (il : (interior L).Nonempty) (t : ℝ) (ht : 0 ≤ t) :
    vol (K+t • L) = vol K + t * (3 * V3 K K L) + t^2 * (3 * V3 K L L) + t^3 * vol L := by
  have h := volume_rd3_minkowski3 hk hl hk ik il ik zero_le_one ht le_rfl
  simp only [zero_smul_set_eq hk.nonempty,one_smul,add_zero_singleton,
    zero_pow (by decide : (2:ℕ) ≠ 0),zero_pow (by decide : (3:ℕ) ≠ 0),
    zero_mul,mul_zero,add_zero] at h
  unfold vol
  linarith only [h]

private def slope (K L : Set (Rd 3)) :=
  (4 * vol (K+(1:ℝ) • L) - vol (K+(2:ℝ) • L) - 3 * vol K + 4 * vol L) / 2

private def quad (K L : Set (Rd 3)) :=
  vol (K+(1:ℝ) • L) - vol K - slope K L - vol L

private lemma cubic {K L : Set (Rd 3)} (hk : HasHRep K) (hl : HasHRep L)
    (t : ℝ) (ht : 0 ≤ t) :
    vol (K+t • L) = vol K + t*slope K L + t^2*quad K L + t^3*vol L := by
  have l (A : Set (Rd 3)) (h : HasHRep A) :
      Tendsto (fun n => vol (thick A n)) atTop (𝓝 (vol A)) :=
    tendsto_volume_add_eps_unitCube h.isCompact zero_le_one
  have lt₁ := thick_limit hk hl 1 zero_le_one
  have lt₂ := thick_limit hk hl 2 (by norm_num)
  have lk := l K hk
  have ll := l L hl
  have ls : Tendsto (fun n => slope (thick K n) (thick L n)) atTop (𝓝 (slope K L)) :=
    ((((lt₁.const_mul 4).sub lt₂).sub (lk.const_mul 3)).add (ll.const_mul 4)).div_const 2
  have lq : Tendsto (fun n => quad (thick K n) (thick L n)) atTop (𝓝 (quad K L)) :=
    ((lt₁.sub lk).sub ls).sub ll
  have lr := ((lk.add (ls.const_mul t)).add (lq.const_mul (t^2))).add (ll.const_mul (t^3))
  apply tendsto_nhds_unique (thick_limit hk hl t ht)
  apply lr.congr
  intro n
  obtain ⟨hA,iA⟩ := thick_H hk n
  obtain ⟨hB,iB⟩ := thick_H hl n
  have he := full_cubic hA hB iA iB
  change vol (thick K n) + t*slope (thick K n) (thick L n) +
    t^2*quad (thick K n) (thick L n) + t^3*vol (thick L n) =
    vol (thick K n + t • thick L n)
  rw [quad,slope,he t ht,he 1 zero_le_one,he 2 (by norm_num)]
  ring

/-- A cubic expansion with a nonnegative linear coefficient. -/
theorem facet_cubic {K L : Set (Rd 3)} (hk : HasHRep K) (hl : HasHRep L) :
    ∃ b c : ℝ, 0 ≤ b ∧ ∀ t : ℝ, 0 ≤ t →
      vol (K+t • L) = vol K + t*b + t^2*c + t^3*vol L := by
  refine ⟨slope K L,quad K L,?_,cubic hk hl⟩
  obtain ⟨x,hx⟩ := hl.nonempty
  have h (t : ℝ) (ht : 0 < t) : 0 ≤ slope K L + t*quad K L + t^2*vol L := by
    have sub : (t • x) +ᵥ K ⊆ K + t • L := by
      rintro _ ⟨y,hy,rfl⟩
      exact ⟨_,hy,_,⟨x,hx,rfl⟩,add_comm _ _⟩
    have h : (volume ((t • x) +ᵥ K)).toReal ≤ (volume (K + t • L)).toReal := ENNReal.toReal_mono (hk.add (hl.smul ht)).isCompact.measure_lt_top.ne
      (measure_mono sub)
    rw [measure_vadd] at h
    apply le_of_mul_le_mul_left _ ht
    linarith only [show vol K ≤ vol (K+t • L) from h, cubic hk hl t ht.le]
  have cont : Continuous (fun t : ℝ => slope K L + t*quad K L + t^2*vol L) := by fun_prop
  have lim : Tendsto (fun t : ℝ => slope K L + t*quad K L + t^2*vol L) (𝓝[>] 0)
      (𝓝 (slope K L)) := by simpa using cont.continuousWithinAt (x := 0) (s := Set.Ioi 0) |>.tendsto
  exact ge_of_tendsto lim (eventually_mem_nhdsWithin.mono fun t ht => h t ht)

end EnclosingTetrahedron.Sections





/-!
# A four-dimensional parallel volume estimate

For nested polytopes P ⊆ K ⊆ v + A P, expand the areas of the
three-dimensional support faces of K + tP. The pyramid formula gives
a quartic for its volume. Its derivative is the same sum of areas
weighted only by the supports of P. Comparing the coefficients gives
the two monotonicity inequalities we need.
-/

noncomputable section
open MeasureTheory Set Filter Topology Finset
open scoped RealInnerProductSpace Pointwise
namespace EnclosingTetrahedron.Sections

private def q (v b c d e t : ℝ) := v + b*t + c*t^2 + d*t^3 + e*t^4

private lemma derivative {v b c d e : ℝ} (t : ℝ) :
    HasDerivAt (q v b c d e) (b+2*c*t+3*d*t^2+4*e*t^3) t := by
  have h := hasDerivAt_id' t
  have h' := ((((h.const_mul b).const_add v).add ((h.pow 2).const_mul c)).add
    ((h.pow 3).const_mul d)).add ((h.pow 4).const_mul e)
  convert h' using 1 <;> first | rfl | ring

private lemma compare_coeffs {K P : Set (Rd 4)}
    (hp : HasHRep P) {v b c d e f g h k : ℝ}
    (poly : ∀ t : ℝ, 0 < t → vol (K+t • P) = q v b c d e t)
    (diff : ∀ t : ℝ, 0 < t →
      Tendsto (fun r : ℝ => (vol ((K+t • P)+r • P)-vol (K+t • P))/r)
        (𝓝[>] 0) (𝓝 (f+t*g+t^2*h+t^3*k))) :
    b = f ∧ 2*c = g ∧ 3*d = h ∧ 4*e = k := by
  have he (t : ℝ) (ht : 0 < t) :
      b+2*c*t+3*d*t^2+4*e*t^3 = f+t*g+t^2*h+t^3*k := by
    apply tendsto_nhds_unique _ (diff t ht)
    apply (derivative (v := v) (b := b) (c := c) (d := d) (e := e) t).tendsto_slope_zero_right.congr'
    filter_upwards [self_mem_nhdsWithin] with r hr
    have hr' : 0 < r := hr
    change r⁻¹ • (q v b c d e (t+r) - q v b c d e t) =
      (vol ((K+t • P)+r • P)-vol (K+t • P))/r
    rw [add_assoc,← hp.convex.add_smul ht.le hr'.le,poly _ (add_pos ht hr'),
      poly t ht,smul_eq_mul,div_eq_inv_mul]
  have h1 := he 1 (by norm_num)
  have h2 := he 2 (by norm_num)
  have h3 := he 3 (by norm_num)
  have h4 := he 4 (by norm_num)
  constructor
  · linarith
  exact ⟨by linarith,by linarith,by linarith⟩

set_option maxHeartbeats 1200000 in
theorem parallel_polytope {K P : Set (Rd 4)} (hk : HasHRep K) (hp : HasHRep P)
    (ip : (interior P).Nonempty) (hpk : P ⊆ K) {w : Rd 4} {A : ℝ}
    (ha : 0 ≤ A) (hkp : K ⊆ w +ᵥ A • P) {t : ℝ} (ht : 0 < t) :
    vol (K+t • P) ≤ (1+4*t+6*t^2)*vol K + (4*A*t^3+t^4)*vol P := by
  obtain ⟨U,hU⟩ := hk.add hp
  have ik := ip.mono (interior_mono hpk)
  let J := {u // u ∈ U}
  let n (i : J) := hU.2.2.1 i.val i.property
  let a (i : J) := supportFun K i.val
  let b (i : J) := supportFun P i.val
  let x (i : J) := faceVol K i.val (n i)
  let y (i : J) := faceVol P i.val (n i)
  have af (i : J) := facet_cubic (hk.faceSlice (n i)) (hp.faceSlice (n i))
  choose m l hm he using af
  have face (i : J) (s : ℝ) (hs : 0 < s) :
      faceVol (K+s • P) i.val (n i) = x i + s*m i + s^2*l i + s^3*y i := by
    rw [faceVol, faceSlice_add hk.isCompact hk.nonempty (hp.isCompact.smul s)
      hp.nonempty.smul_set, faceSlice_smul hp.isCompact hp.nonempty hs]
    exact he i s hs.le
  have normals (s : ℝ) (hs : 0 ≤ s) : IsHPolytope U (K+s • P) := by
    simpa using common_normals_minkowski2 hk hp ik ip hU zero_le_one hs (by linarith)
  have pk : IsHPolytope U K := by
    simpa [zero_smul_set_eq hp.nonempty,add_zero_singleton] using normals 0 le_rfl
  have pp : IsHPolytope U P := by
    simpa [zero_smul_set_eq hk.nonempty,zero_singleton_add] using
      common_normals_minkowski2 hk hp ik ip hU le_rfl zero_le_one (by norm_num)
  let S (f g : J → ℝ) := ∑ i ∈ U.attach, f i * g i
  have sx : S a x = 4*vol K := by
    simpa [vol,S,a,x] using (volume_hPolytope_eq_sum_faceVol pk ik).symm
  have sy : S b y = 4*vol P := by
    simpa [vol,S,b,y] using (volume_hPolytope_eq_sum_faceVol pp ip).symm
  let C := (S a m + S b x)/4
  let D := (S a l + S b m)/4
  let E₃ := (S a y + S b l)/4
  have expand (f : J → ℝ) (s : ℝ) (hs : 0 < s) :
      ∑ i ∈ U.attach, f i * faceVol (K+s • P) i.val (n i) =
      S f x + s*S f m + s^2*S f l + s^3*S f y := by
    simp only [face _ s hs,S,mul_add,sum_add_distrib,mul_sum]
    simp only [mul_left_comm (f _) s, mul_left_comm (f _) (s^2), mul_left_comm (f _) (s^3)]
  have poly (s : ℝ) (hs : 0 < s) :
      vol (K+s • P) = q (vol K) C D E₃ (vol P) s := by
    have h := volume_hPolytope_eq_sum_faceVol (normals s hs.le)
      (add_nonempty_interior ik hp.nonempty.smul_set)
    have h' : 4*vol (K+s • P) =
        (∑ i ∈ U.attach, a i * faceVol (K+s • P) i.val (n i)) +
        s * ∑ i ∈ U.attach, b i * faceVol (K+s • P) i.val (n i) := by
      rw [mul_sum,← sum_add_distrib]
      refine (show 4*vol (K+s • P) = _ from by simpa [vol] using h).trans ?_
      apply sum_congr rfl
      intro i _
      rw [supportFun_add hk.isCompact hk.nonempty (hp.isCompact.smul s) hp.nonempty.smul_set,
        supportFun_smul hp.isCompact hp.nonempty hs.le]
      dsimp [a,b]
      ring
    rw [expand a s hs,expand b s hs,sx,sy] at h'
    unfold q C D E₃
    linarith only [h']
  have diff (s : ℝ) (hs : 0 < s) :
      Tendsto (fun r : ℝ => (vol ((K+s • P)+r • P)-vol (K+s • P))/r) (𝓝[>] 0)
        (𝓝 (S b x + s*S b m + s^2*S b l + s^3*S b y)) := by
    rw [← expand b s hs]
    exact tendsto_volume_add_smul_sub_div (normals s hs.le)
      (add_nonempty_interior ik hp.nonempty.smul_set) hp.isCompact hp.convex hp.nonempty
  obtain ⟨hC,hD,hE,_⟩ := compare_coeffs hp poly diff
  have mono (f : J → ℝ) (hf : ∀ i, 0 ≤ f i) : S b f ≤ S a f := by
    apply sum_le_sum
    intro i _
    obtain ⟨z,hz,eq⟩ := supportFun_attained hp.isCompact hp.nonempty i.val
    exact mul_le_mul_of_nonneg_right (eq.ge.trans (inner_le_supportFun hk.isCompact (hpk hz) _)) (hf i)
  have hc : C ≤ 4 * vol K := hC.trans_le ((mono x (fun _ => ENNReal.toReal_nonneg)).trans_eq sx)
  have hd : D ≤ 6 * vol K := by
    have h := mono m hm
    unfold C at hc hC
    linarith only [hc,hC,hD,h]
  have hy : S a y ≤ A*S b y := by
    have zero : ∑ i ∈ U.attach, ⟪i.val,w⟫ * y i = 0 := sum_inner_mul_faceVol_eq_zero pp ip w
    rw [← zero_add (A*S b y),← zero]
    unfold S
    rw [mul_sum, ← sum_add_distrib]
    apply sum_le_sum
    intro i _
    obtain ⟨z,hz,eq⟩ := supportFun_attained hk.isCompact hk.nonempty i.val
    obtain ⟨_,⟨v,hv,rfl⟩,rfl⟩ := hkp hz
    have h : a i ≤ ⟪i.val,w⟫ + A*b i := by
      unfold a b
      dsimp only at eq
      rw [← eq,vadd_eq_add,inner_add_right,real_inner_smul_right]
      exact add_le_add le_rfl (mul_le_mul_of_nonneg_left (inner_le_supportFun hp.isCompact hv _) ha)
    rw [← mul_assoc,← add_mul]
    exact mul_le_mul_of_nonneg_right h ENNReal.toReal_nonneg
  have he₃ : E₃ ≤ 4*A*vol P := by
    rw [sy] at hy
    unfold E₃ at hE ⊢
    linarith only [hE,hy]
  rw [poly t ht,q]
  linarith only [mul_le_mul_of_nonneg_right hc ht.le,
    mul_le_mul_of_nonneg_right hd (sq_nonneg t),
    mul_le_mul_of_nonneg_right he₃ (pow_nonneg ht.le 3)]

end EnclosingTetrahedron.Sections



/-!
# Circumscribed polytope approximation with a fixed outer constraint
-/

noncomputable section
open MeasureTheory Set Filter Topology
open scoped RealInnerProductSpace Pointwise ENNReal
namespace EnclosingTetrahedron.Sections

private lemma outer {K C : Set (Rd 4)} (hk : IsCompact K) (hc : Convex ℝ K)
    (hn : K.Nonempty) (hC : HasHRep C) (hs : K ⊆ C)
    {r : ℝ} (hr : vol K < r) :
    ∃ Q, HasHRep Q ∧ K ⊆ Q ∧ Q ⊆ C ∧ vol Q < r := by
  classical
  have hr' : volume K < ENNReal.ofReal r := (ENNReal.lt_ofReal_iff_toReal_lt
    hk.measure_lt_top.ne).mpr hr
  obtain ⟨G,hG,ho,hg⟩ := K.exists_isOpen_lt_of_lt _ hr'
  let O (u : Rd 4) := {x | supportFun K u < ⟪u,x⟫}
  have cover : C \ G ⊆ ⋃ u, O u := by
    rintro x ⟨_,hx⟩
    obtain ⟨f,b,hf,hx'⟩ := geometric_hahn_banach_closed_point hc hk.isClosed
      (show x ∉ K from fun h => hx (hG h))
    let u := (InnerProductSpace.toDual ℝ (Rd 4)).symm f
    have eq (y : Rd 4) : ⟪u,y⟫ = f y := by simp [u]
    apply mem_iUnion.mpr
    refine ⟨u,?_⟩
    obtain ⟨y,hy,h⟩ := supportFun_attained hk hn u
    change supportFun K u < ⟪u,x⟫
    rw [← h,eq,eq]
    exact (hf y hy).trans hx'
  obtain ⟨S,hS⟩ := (hC.isCompact.diff ho).elim_finite_subcover O
    (fun u => isOpen_lt continuous_const (by fun_prop)) cover
  let Q := {x ∈ C | ∀ u ∈ S, ⟪u,x⟫ ≤ supportFun K u}
  have kq : K ⊆ Q := fun x hx => ⟨hs hx,fun u _ => inner_le_supportFun hk hx u⟩
  have qc : Q ⊆ C := fun x hx => hx.1
  have qg : Q ⊆ G := by
    intro x hx
    by_contra h
    obtain ⟨u,hu⟩ := mem_iUnion.mp (hS ⟨hx.1,h⟩)
    obtain ⟨h',hg'⟩ := mem_iUnion.mp hu
    exact (hx.2 u h').not_gt hg'
  have hf := hC.isCompact.isBounded.subset qc
  have hq : HasHRep Q := by
    obtain ⟨U,hU⟩ := hC
    apply hasHRep_of_list (hn.mono kq) hf
      (U.toList.map (fun u => (u,supportFun C u)) ++
       S.toList.map (fun u => (u,supportFun K u)))
    ext x
    have he : x ∈ C ↔ ∀ u ∈ U, ⟪u,x⟫ ≤ supportFun C u := Set.ext_iff.mp hU.2.2.2 x
    simp [Q,he]
    constructor
    · rintro ⟨h₁,h₂⟩ a _ (⟨ha,rfl⟩|⟨ha,rfl⟩)
      · exact h₁ a ha
      · exact h₂ a ha
    · intro h
      exact ⟨fun a ha => h a _ (.inl ⟨ha,rfl⟩),fun a ha => h a _ (.inr ⟨ha,rfl⟩)⟩
  exact ⟨Q,hq,kq,qc,(ENNReal.lt_ofReal_iff_toReal_lt hq.isCompact.measure_lt_top.ne).mp
    ((measure_mono qg).trans_lt hg)⟩

theorem parallel {K P : Set (Rd 4)} (hk : IsCompact K) (hc : Convex ℝ K) (hp : HasHRep P)
    (ip : (interior P).Nonempty) (hpk : P ⊆ K) {w : Rd 4} {A : ℝ}
    (ha : 0 < A) (hkp : K ⊆ w +ᵥ A • P) {t : ℝ} (ht : 0 < t) :
    vol (K+t • P) ≤ (1+4*t+6*t^2)*vol K + (4*A*t^3+t^4)*vol P := by
  have h (r : ℝ) (hr : vol K < r) :
      vol (K+t • P) ≤ (1+4*t+6*t^2)*r + (4*A*t^3+t^4)*vol P := by
    obtain ⟨Q,hq,hkq,hqp,hr'⟩ := outer hk hc (hp.nonempty.mono hpk)
      ((hp.smul ha).vadd w) hkp hr
    have sub : K+t • P ⊆ Q+t • P := by
      rintro _ ⟨x,hx,y,hy,rfl⟩
      exact Set.add_mem_add (hkq hx) hy
    apply le_trans (show vol (K+t • P) ≤ vol (Q+t • P) from
      ENNReal.toReal_mono (hq.isCompact.add (hp.isCompact.smul t)).measure_lt_top.ne (measure_mono sub))
    exact (parallel_polytope hq hp ip (hpk.trans hkq) ha.le hqp ht).trans
      (add_le_add (mul_le_mul_of_nonneg_left hr'.le (by positivity)) le_rfl)
  have hcont : Continuous (fun r : ℝ => (1+4*t+6*t^2)*r + (4*A*t^3+t^4)*vol P) := by fun_prop
  exact ge_of_tendsto (hcont.continuousWithinAt (s := Set.Ioi (vol K)) (x := vol K)).tendsto
    (eventually_mem_nhdsWithin.mono fun r hr => h r hr)

end EnclosingTetrahedron.Sections
