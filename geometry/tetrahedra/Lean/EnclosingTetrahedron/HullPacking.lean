import EnclosingTetrahedron.UniformFinite
import EnclosingTetrahedron.SimplexHull

open Finset Matrix
noncomputable section
namespace EnclosingTetrahedron.Uniform
/-!
# A planar support chain without a sorting algorithm

Subdivide a chord at a maximizer of its outward normal. If the chord is
not already exposed, the maximizer lies strictly between its endpoints
in both coordinates. The number of remaining abscissas decreases.
-/
namespace Hull
variable {d : ℕ}
abbrev V (d : ℕ) := Pt (d+1)
variable {S : Set (V d)} {i j : Idx d} {a b : V d}

def z (x : V d) (k : Idx d) := x k - 1

def cross (i j : Idx d) (a b : V d) := z a i * z b j - z a j * z b i

def Top (S : Set (V d)) (i j : Idx d) (a : V d) :=
  a ∈ S ∧ ∃ u v : ℝ, 0 < u ∧ 0 < v ∧ ∀ x ∈ S, u*x i + v*x j ≤ u*a i + v*a j

lemma top_of_support {u v : ℝ} (hu : 0 < u) (hv : 0 < v) (ha : a ∈ S)
    (h : ∀ x ∈ S, u*x i + v*x j ≤ u*a i + v*a j) : Top S i j a := ⟨ha,u,v,hu,hv,h⟩

lemma Top.weak (ht : Top S i j a) : ∀ x ∈ S, (a i ≤ x i → x j ≤ a j) ∧ (a j ≤ x j → x i ≤ a i) := by
  obtain ⟨_,u,v,hu,hv,h⟩ := ht
  intro x hx
  constructor
  · intro he
    apply le_of_mul_le_mul_left _ hv
    linarith [h x hx,mul_le_mul_of_nonneg_left he hu.le]
  · intro he
    apply le_of_mul_le_mul_left _ hu
    linarith [h x hx,mul_le_mul_of_nonneg_left he hv.le]

def chord (i j : Idx d) (a b x : V d) := cross i j x b - cross i j x a

lemma chord_eq (i j : Idx d) (a b x : V d) :
    chord i j a b x = (b j-a j)*z x i + (a i-b i)*z x j := by
  unfold chord cross z
  ring

lemma chord_a (i j : Idx d) (a b : V d) : chord i j a b a = cross i j a b := by
  simp [chord,cross,mul_comm]

lemma chord_b (i j : Idx d) (a b : V d) : chord i j a b b = cross i j a b := by
  unfold chord cross
  ring

def between (S : Set (V d)) (i : Idx d) (a b : V d) :=
  {x ∈ S | b i < x i ∧ x i < a i}

/-- A functional on intervals that can combine disjoint interiors can
collect the entire projected support contribution of any fixed point. -/
theorem chain {a b : V d} (hs : S.Finite) (P : ℝ → ℝ → ℝ → Prop)
    (zero : ∀ l, P l l 0)
    (glue : ∀ l m h u v, l ≤ m → m ≤ h → P m h u → P l m v → P l h (u+v))
    (one : ∀ a b : V d, a ∈ S → b ∈ S → b i < a i → a j < b j →
      (∀ x ∈ S, chord i j a b x ≤ cross i j a b) →
      ∀ x ∈ S, P (b i) (a i) (chord i j a b x))
    (ha : Top S i j a) (hb : Top S i j b) (hle : b i ≤ a i)
    (hle' : a j ≤ b j) (x : V d) (hx : x ∈ S) :
    P (b i) (a i) (chord i j a b x) := by
  have hf : (between S i a b).Finite := hs.subset (fun _ h => h.1)
  rcases hle.eq_or_lt with he|hi
  · have hj := le_antisymm hle' ((ha.weak b hb.1).1 he.ge)
    rw [chord_eq,he,hj,sub_self,sub_self,zero_mul,zero_mul,add_zero]
    exact zero _
  have hj : a j < b j := lt_of_not_ge fun h => hi.not_ge ((hb.weak a ha.1).2 h)
  obtain ⟨c,hc,hmax⟩ := hs.isCompact.exists_isMaxOn ⟨a,ha.1⟩
    (show Continuous (chord i j a b) by unfold chord cross z;fun_prop).continuousOn
  by_cases h : chord i j a b c ≤ cross i j a b
  · exact one a b ha.1 hb.1 hi hj (fun _ hy => (hmax hy).trans h) x hx
  have hc' : Top S i j c := by
    apply top_of_support (sub_pos.mpr hj) (sub_pos.mpr hi) hc
    intro y hy
    have hm : chord i j a b y ≤ chord i j a b c := hmax hy
    simp only [chord_eq,z] at hm
    linarith
  have ca : b i < c i ∧ c i < a i := by
    have m₁ := lt_of_not_ge h
    have m₂ := m₁
    rw [← chord_a i j a b,chord_eq,chord_eq] at m₁
    rw [← chord_b i j a b,chord_eq,chord_eq] at m₂
    unfold z at m₁ m₂
    constructor
    · obtain ⟨u,v,hu,hv,hh⟩ := hb.2
      by_contra! he
      have r := mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr (hh a ha.1))
        (sub_nonneg.mpr he)
      have w := mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr (hh c hc))
        (sub_nonneg.mpr hi.le)
      linarith only [r,w,mul_lt_mul_of_pos_left m₂ hv]
    · obtain ⟨u,v,hu,hv,hh⟩ := ha.2
      by_contra! he
      have r := mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr (hh b hb.1))
        (sub_nonneg.mpr he)
      have w := mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr (hh c hc))
        (sub_nonneg.mpr hi.le)
      linarith only [r,w,mul_lt_mul_of_pos_left m₁ hv]
  have m : c ∈ between S i a b := ⟨hc,ca⟩
  have hl : between S i a c ⊂ between S i a b :=
    ⟨fun _ hy => ⟨hy.1,ca.1.trans hy.2.1,hy.2.2⟩,fun e => (e m).2.1.false⟩
  have hr : between S i c b ⊂ between S i a b :=
    ⟨fun _ hy => ⟨hy.1,hy.2.1,hy.2.2.trans ca.2⟩,fun e => (e m).2.2.false⟩
  have eq : chord i j a b x = chord i j a c x + chord i j c b x := by
    unfold chord
    ring
  rw [eq]
  apply glue _ (c i) _ _ _ ca.1.le ca.2.le
  · exact chain hs P zero glue one ha hc' ca.2.le ((hc'.weak a ha.1).1 ca.2.le) x hx
  · exact chain hs P zero glue one hc' hb ca.1.le ((hb.weak c hc).1 ca.1.le) x hx
termination_by (between S i a b).ncard
decreasing_by
  · exact Set.ncard_lt_ncard hl hf
  · exact Set.ncard_lt_ncard hr hf

end Hull

/-!
# Packing open simplices by compact approximation

A packing records a lower bound on the normalized volume available to
a predicate. Taking compact subsets keeps the predicate itself free of
measurability requirements.
-/
namespace Hull
open MeasureTheory Simplex Filter Topology
variable {d : ℕ} {K : Set (V d)}

def size (A : Set (Pt d)) := (d.factorial : ℝ) * (volume A).toReal

def Pack (K : Set (V d)) (P : V d → Prop) (r : ℝ) : Prop :=
  ∀ s : ℝ, s < r → ∃ A : Set (Pt d), IsCompact A ∧
    A ⊆ chart '' {x | x ∈ K ∧ P x} ∧ s ≤ size A

variable {P Q R : V d → Prop} {r s : ℝ}

lemma emptyPack (h : r ≤ 0) : Pack K P r := by
  intro a ha
  exact ⟨∅,isCompact_empty,Set.empty_subset _,by simpa [size] using (ha.le.trans h)⟩

lemma Pack.mono (h : Pack K P r) (hp : ∀ x, P x → Q x) (hs : s ≤ r) : Pack K Q s := by
  intro a ha
  obtain ⟨A,hA,hk,hb⟩ := h a (ha.trans_le hs)
  exact ⟨A,hA,hk.trans (Set.image_mono fun x hx => ⟨hx.1,hp x hx.2⟩),hb⟩

lemma chart_inj {x y : V d} (hx : ∑ i, x i = d) (hy : ∑ i, y i = d)
    (h : chart x = chart y) : x = y := by
  have he (i : Fin d) : x i.succ = y i.succ := congrFun h i
  rw [Fin.sum_univ_succ] at hx hy
  simp_rw [he] at hx
  funext i
  cases i using Fin.cases with
  | zero => linarith
  | succ i => exact he i

def Normal (K : Set (V d)) := ∀ x ∈ K, ∑ i, x i = d

lemma Pack.add (h : Pack K P r) (g : Pack K Q s) (hn : Normal K)
    (hd : ∀ x, P x → Q x → False) (hp : ∀ x, P x → R x) (hq : ∀ x, Q x → R x) :
    Pack K R (r+s) := by
  intro a ha
  let e := (r+s-a)/2
  obtain ⟨A,hA,hk,hb⟩ := h (r-e) (by unfold e;linarith)
  obtain ⟨B,hB,hl,hc⟩ := g (s-e) (by unfold e;linarith)
  have hdis : Disjoint A B := by
    refine Set.disjoint_left.mpr fun x hx hy => ?_
    obtain ⟨u,⟨hu,pu⟩,eu⟩ := hk hx
    obtain ⟨v,⟨hv,pv⟩,ev⟩ := hl hy
    have := chart_inj (hn _ hu) (hn _ hv) (eu.trans ev.symm)
    subst v
    exact hd u pu pv
  refine ⟨A ∪ B,hA.union hB,Set.union_subset
    (hk.trans (Set.image_mono fun x hx => ⟨hx.1,hp x hx.2⟩))
    (hl.trans (Set.image_mono fun x hx => ⟨hx.1,hq x hx.2⟩)),?_⟩
  have eq : size (A ∪ B) = size A + size B := by
    unfold size
    rw [measure_union hdis hB.measurableSet,
      ENNReal.toReal_add hA.measure_lt_top.ne hB.measure_lt_top.ne,mul_add]
  rw [eq]
  unfold e at hb hc
  linarith

lemma Pack.sum {ι : Type} (I : Finset ι) (hn : Normal K)
    (F : ι → V d → Prop) (w : ι → ℝ) (hf : ∀ i ∈ I, Pack K (F i) (w i))
    (hd : ∀ i ∈ I, ∀ j ∈ I, ∀ x, F i x → F j x → i = j) :
    Pack K (fun x => ∃ i ∈ I, F i x) (∑ i ∈ I, w i) := by
  classical
  induction I using Finset.induction_on with
  | empty => exact emptyPack (by simp)
  | @insert i I hi ih =>
    rw [sum_insert hi]
    have ins := fun j (h : j ∈ I) => show j ∈ insert i I from mem_insert_of_mem h
    apply (hf i (mem_insert_self _ _)).add (ih (fun j h => hf _ (ins j h))
      (fun j h k g => hd _ (ins j h) _ (ins k g))) hn
    · rintro x h ⟨j,hj,hx⟩
      exact hi ((hd i (mem_insert_self _ _) j (ins j hj) x h hx) ▸ hj)
    · exact fun _ h => ⟨i,mem_insert_self _ _,h⟩
    · rintro x ⟨j,hj,hx⟩
      exact ⟨j,ins j hj,hx⟩

lemma Pack.bound (h : Pack K P r) (hk : IsCompact K) : r ≤ size (chart '' K) := by
  apply le_of_forall_lt_imp_le_of_dense
  intro s hs
  obtain ⟨A,_,ha,hb⟩ := h s hs
  have hsub : A ⊆ chart '' K := ha.trans (Set.image_mono fun _ h => h.1)
  have hc := hk.image (show Continuous (chart (d := d)) by unfold chart;fun_prop)
  exact hb.trans (mul_le_mul_of_nonneg_left (measureReal_mono hsub hc.measure_lt_top.ne)
    (by positivity))

def mix (v : Idx d → V d) (w : V d) : V d := fun i => ∑ j, w j * v j i

lemma pack_simplex (hc : Convex ℝ K) (v : Idx d → V d) (hv : ∀ i, v i ∈ K)
    (h : ∀ w : V d, (∀ i, 0 < w i) → ∑ i, w i = 1 → P (mix v w)) :
    Pack K P |(edges (chart ∘ v)).det| := by
  let M := edges (chart ∘ v)
  let c := ((d:ℝ)+1)⁻¹
  have hp : 0 < c := by unfold c; positivity
  have hlim : Tendsto (fun t : ℝ => |((1-t) • M).det|) (𝓝[>] 0) (𝓝 |M.det|) := by
    have hh : Continuous (fun t : ℝ => |((1-t) • M).det|) := by
      simp_rw [det_smul];fun_prop
    simpa using (hh.continuousWithinAt (x := 0) (s := Set.Ioi 0)).tendsto
  intro s hs
  obtain ⟨t,ht,ht1,ht2⟩ := (eventually_mem_nhdsWithin.and
    (((gt_mem_nhds (show (0:ℝ) < 1 by norm_num)).filter_mono nhdsWithin_le_nhds).and
      (hlim.eventually (lt_mem_nhds hs)))).exists
  have ht0 : 0 < t := ht
  have ht' : 0 < 1-t := sub_pos.mpr ht1
  let b : Pt d := fun i => (1-t)*v 0 i.succ + t*c*∑ j, v j i.succ
  refine ⟨transform ((1-t) • M) b '' standard d,transform_compact (standard_compact _) _ _,?_,?_⟩
  · rintro _ ⟨x,hx,rfl⟩
    let u : V d := Fin.cons (α := fun _ => ℝ) (1-∑ j, x j) x
    let w : V d := fun i => (1-t)*u i + t*c
    have hw (i) : 0 < w i := by
      have hu : 0 ≤ u i := by
        cases i using Fin.cases with
        | zero => exact sub_nonneg.mpr hx.2
        | succ j => exact hx.1 j
      unfold w
      positivity
    have hs' : ∑ i, w i = 1 := by
      have he : (∑ i, u i) = 1 := by simp [u,Fin.sum_univ_succ]
      simp only [w,sum_add_distrib,← mul_sum,he,sum_const,card_univ,Fintype.card_fin,
        nsmul_eq_mul,Nat.cast_add,Nat.cast_one,c]
      field_simp
      ring
    have hm : mix v w ∈ K := by
      have hh := hc.sum_mem (t := univ) (w := w) (z := v)
        (fun i _ => (hw i).le) hs' (fun i _ => hv i)
      rwa [show mix v w = ∑ i, w i • v i by ext k; simp [mix,Finset.sum_apply]]
    refine ⟨mix v w,⟨hm,h _ hw hs'⟩,?_⟩
    ext i
    simp only [chart,mix,w,add_mul,mul_assoc,sum_add_distrib,← mul_sum,transform,
      Pi.add_apply,b,mulVec,dotProduct,Matrix.smul_apply,smul_eq_mul,M,edges,Function.comp_apply,
      of_apply]
    simp only [sub_mul,sum_sub_distrib,← mul_sum]
    rw [Fin.sum_univ_succ (fun j => u j * v j i.succ)]
    simp only [u,Fin.cons_zero,Fin.cons_succ]
    simp_rw [mul_comm (x _) (v _ _)]
    try rw [← mul_sum]
    ring
  · rw [size,volume_transform,volume_standard,ENNReal.toReal_ofReal (by positivity)]
    exact ht2.le.trans_eq (by field_simp)

end Hull

/-!
# Replacing one or two vertices of the centroid simplex

The rank-two determinant lemma computes volumes in any chart, even when
one of the changed vertices is the one removed by the chart.
-/
namespace Hull
open Simplex
variable {d : ℕ}

def patch (i j : Idx d) (a b : V d) (k : Idx d) :=
  if k = i then a else if k = j then b else centroid k

def readRow (i : Idx d) (k : Fin d) : ℝ :=
  (if k.succ = i then 1 else 0) - (if 0 = i then 1 else 0)

lemma read_sum (i : Idx d) (x : V d) (h : ∑ k, x k = 0) :
    ∑ k : Fin d, readRow i k * x k.succ = x i := by
  cases i using Fin.cases with
  | zero =>
    rw [Fin.sum_univ_succ] at h
    simp [readRow]
    linarith
  | succ i => simp [readRow,ite_mul,(Fin.succ_ne_zero i).symm]

lemma centroid_total (i : Idx d) : (∑ k, centroid i k) = d := by
  have e (k : Idx d) : centroid i k = 1 - (if k = i then 1 else 0) := by
    unfold centroid; split <;> norm_num
  simp [e,sum_sub_distrib]

lemma patch_det {i j : Idx d} (hne : i ≠ j) (a b : V d)
    (ha : ∑ k, a k = d) (hb : ∑ k, b k = d) :
    |(edges (chart ∘ patch i j a b)).det| = |cross i j a b| := by
  let x : V d := fun k => a k - centroid i k
  let y : V d := fun k => b k - centroid j k
  let A : Matrix (Fin d) (Fin 2) ℝ := Matrix.of fun k => ![x k.succ,y k.succ]
  let B : Matrix (Fin 2) (Fin d) ℝ := Matrix.of ![readRow i,readRow j]
  have e (k l) : patch i j a b k l = centroid k l +
      x l * (if k = i then 1 else 0) + y l * (if k = j then 1 else 0) := by
    by_cases h : k = i
    · subst k; simp [patch,x,hne]
    · by_cases h' : k = j
      · subst k; simp [patch,y,h]
      · simp [patch,h,h']
  have he : edges (chart ∘ patch i j a b) = -(1 - A*B) := by
    ext k l
    have he' (k l : Idx d) : centroid l k = 1 - (if k = l then 1 else 0) := by
      unfold centroid; split <;> norm_num
    simp only [edges,of_apply,Function.comp_apply,chart,e,Matrix.neg_apply,Matrix.sub_apply,
      Matrix.mul_apply,Fin.sum_univ_two,A,B,Matrix.cons_val_zero,Matrix.cons_val_one,
      readRow,he',Matrix.one_apply,Fin.succ_inj,Fin.succ_ne_zero,↓reduceIte]
    ring
  have hx : ∑ k, x k = 0 := by simp [x,sum_sub_distrib,ha,centroid_total]
  have hy : ∑ k, y k = 0 := by simp [y,sum_sub_distrib,hb,centroid_total]
  rw [he,det_neg,abs_mul,abs_pow,abs_neg,abs_one,one_pow,one_mul,det_one_sub_mul_comm,
    det_fin_two]
  simp only [Matrix.sub_apply,Matrix.mul_apply,A,B,of_apply,Matrix.cons_val_zero,
    Matrix.cons_val_one,read_sum _ x hx,read_sum _ y hy]
  congr 1
  simp [x,y,cross,z,centroid,hne,hne.symm]
  ring

lemma mix_patch {i j : Idx d} (hne : i ≠ j) (a b w : V d)
    (hw : ∑ k, w k = 1) (k : Idx d) :
    z (mix (patch i j a b) w) k = w i * z a k + w j * z b k -
      (if k = i ∨ k = j then 0 else w k) := by
  have e (l : Idx d) : w l * patch i j a b l k =
      w l + (if l = i then w i * z a k else 0) + (if l = j then w j * z b k else 0) -
        (if l = k then (if k = i ∨ k = j then 0 else w k) else 0) := by
    by_cases h : l = i
    · subst l; by_cases hh : i = k
      · subst k; simp [patch,hne,z];ring
      · simp [patch,hne,hh,z];ring
    by_cases h' : l = j
    · subst l; by_cases hh : j = k
      · subst k; simp [patch,h,z];ring
      · simp [patch,h,hh,z];ring
    by_cases he : l = k
    · subst l; simp [patch,h,h',centroid]
    · simp [patch,h,h',centroid,he,Ne.symm he]
  change (∑ l, w l * patch i j a b l k) - 1 = _
  simp_rw [e]
  simp [sum_add_distrib,sum_sub_distrib,hw]
  ring
end Hull

end EnclosingTetrahedron.Uniform
