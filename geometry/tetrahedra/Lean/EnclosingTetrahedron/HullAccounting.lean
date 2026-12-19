import EnclosingTetrahedron.HullZones

open Finset Matrix
noncomputable section
namespace EnclosingTetrahedron.Uniform
/-!
# Accounting for the full packing

A cell with positive-volume interior has either zero, one or two tight
coordinates. Sum its contribution once, using the increasing orientation
for each pair. Endpoint determinants cancel the single-facet terms.
-/
namespace Hull
variable {d : ℕ} {S K : Set (V d)}
variable {p q : Arr (d+1)} {r : Choices d}

lemma edge_eq (p q : Arr (d+1)) (i j : Idx d) (y : V d) :
    edge p q i j y = level q i j y - gap q i j - gap q j i -
      cross i j (q i) (p i) - cross j i (q j) (p j) := by
  unfold edge chord level cross gap baryP z
  ring

lemma edge_mono (p q : Arr (d+1)) (i j : Idx d) {x y : V d}
    (h : level q i j x ≤ level q i j y) : edge p q i j x ≤ edge p q i j y := by
  rw [edge_eq,edge_eq]
  linarith

def totalEdges (p q : Arr (d+1)) (r : Choices d) :=
  ∑ i, ∑ j, if i < j then edge p q i j (r i j) else 0

def singleZone (S : Set (V d)) (i : Idx d) (x : V d) := ∃ t, Zone S {i} x t

def doubleZone (S : Set (V d)) (i j : Idx d) (x : V d) :=
  i < j ∧ ∃ t, Zone S {i,j} x t

lemma ordered {i j k l : Idx d} {x : V d} (h : doubleZone S i j x)
    (g : doubleZone S k l x) : i = k ∧ j = l := by
  obtain ⟨hi,t,ht⟩ := h
  obtain ⟨hk,s,hs⟩ := g
  have e := (ht.unique hs).2
  have a : i = k ∨ i = l := (show i ∈ ({k,l} : Set (Idx d)) by rw [← e];simp)
  have b : j = k ∨ j = l := (show j ∈ ({k,l} : Set (Idx d)) by rw [← e];simp)
  rcases a with a|a <;> rcases b with b|b
  · exact (hi.ne (a.trans b.symm)).elim
  · exact ⟨a,b⟩
  · subst k; subst l; exact (hi.not_ge hk.le).elim
  · exact (hi.ne (a.trans b.symm)).elim

lemma different {i j k : Idx d} {x : V d} (h : singleZone S i x)
    (g : doubleZone S j k x) : False := by
  obtain ⟨t,ht⟩ := h
  obtain ⟨hj,s,hs⟩ := g
  have e := (ht.unique hs).2
  have a : j = i := (show j ∈ ({i} : Set (Idx d)) by rw [e];simp)
  have b : k = i := (show k ∈ ({i} : Set (Idx d)) by rw [e];simp)
  exact hj.ne (a.trans b.symm)

lemma pair_total (D : Data K S) (hp : Peaks S p) (hq : ∀ i, q i ∈ S)
    (hg : ∀ i j, i ≠ j → 0 < gap q i j) (hr : ∀ i j, r i j ∈ S) :
    Pack K (fun x => ∃ i ∈ univ, ∃ j ∈ univ, doubleZone S i j x) (totalEdges p q r) := by
  unfold totalEdges
  apply Pack.sum univ D.normal (fun i x => ∃ j ∈ univ, doubleZone S i j x)
  · intro i _
    apply Pack.sum univ D.normal (doubleZone S i)
    · intro j _
      split
      next h =>
        obtain ⟨y,hy,hm⟩ := D.finite.isCompact.exists_isMaxOn ⟨q i,hq i⟩
          (show Continuous (level q i j) by unfold level;fun_prop).continuousOn
        exact (edge_pack D hp hq hg h.ne hy (fun x hx => hm hx)).mono
          (fun _ hx => ⟨h,hx⟩) (edge_mono p q i j (hm (hr i j)))
      next => exact emptyPack le_rfl
    · exact fun _ _ _ _ _ h g => (ordered h g).2
  · rintro _ _ _ _ _ ⟨j,_,h⟩ ⟨l,_,g⟩
    exact (ordered h g).1

lemma packing (hd : 0 < d) (D : Data K S) (hk : IsCompact K) (hp : Peaks S p)
    (hq : ∀ i, q i ∈ S) (hg : ∀ i j, i ≠ j → 0 < gap q i j)
    (hr : ∀ i j, r i j ∈ S) :
    1 + (∑ i, z (p i) i) + totalEdges p q r ≤ size (chart '' K) := by
  let _ : Nontrivial (Idx d) := Fin.nontrivial_iff_two_le.mpr (by omega)
  have h₁ : Pack K (fun x => ∃ i ∈ univ, singleZone S i x) (∑ i, z (p i) i) := by
    apply Pack.sum univ D.normal (singleZone S)
    · intro i _
      obtain ⟨j,hj⟩ := exists_ne i
      exact axis_pack D hj.symm (hp.mem i) (hp.max i)
    · rintro i _ j _ x ⟨t,ht⟩ ⟨s,hs⟩
      simpa using (ht.unique hs).2
  obtain ⟨i,hi⟩ := exists_ne (0 : Idx d)
  have h₂ := (core_pack D hi).add h₁ D.normal (by
    rintro x h ⟨j,_,t,ht⟩
    exact ht.exterior h) (R := fun x => (∀ k, z x k ≤ 0) ∨ ∃ i ∈ univ, singleZone S i x)
    (fun _ => Or.inl) (fun _ => Or.inr)
  refine (h₂.add (pair_total D hp hq hg hr) D.normal ?_
    (R := fun _ => True) (fun _ _ => trivial) (fun _ _ => trivial)).bound hk
  rintro x hx ⟨j,_,k,_,hjk⟩
  rcases hx with h|⟨l,_,hl⟩
  · exact hjk.2.choose_spec.exterior h
  · exact different hl hjk

end Hull

namespace Hull
variable {d : ℕ} {p q : Arr (d+1)} {r : Choices d}

lemma twice_total (p : Arr (d+1)) (hs : ∀ i j, levels q r i j = levels q r j i) :
    2 * totalEdges p q r = ∑ i, ∑ j, edge p q i j (r i j) := by
  let w := fun i j => if i < j then edge p q i j (r i j) else 0
  have he (i j : Idx d) : w i j + w j i = edge p q i j (r i j) := by
    rcases lt_trichotomy i j with h|h|h
    · simp [w,h,not_lt.mpr h.le]
    · subst j; simp [w,edge_eq,level,cross,mul_comm]
    · have e : level q i j (r i j) = level q j i (r j i) := hs i j
      simp only [w,h,not_lt.mpr h.le,↓reduceIte,zero_add,edge_eq,e]
      ring
  rw [two_mul]
  change (∑ i, ∑ j, w i j) + (∑ i, ∑ j, w i j) = _
  conv_lhs => rhs; rw [sum_comm]
  rw [← sum_add_distrib]
  refine sum_congr rfl fun i _ => ?_
  rw [← sum_add_distrib]
  exact sum_congr rfl fun j _ => he i j

lemma row_z (x : V d) (hx : ∑ k, x k = d) : ∑ k, z x k = -1 := by
  simp [z,sum_sub_distrib,hx]

lemma row_cross (hp : ∀ i, ∑ k, p i k = d) (hq : ∀ i, ∑ k, q i k = d) :
    (∑ i, ∑ j, cross i j (q i) (p i)) = (∑ i, z (p i) i) - ∑ i, z (q i) i := by
  rw [← sum_sub_distrib]
  refine sum_congr rfl fun i _ => ?_
  simp only [cross,sum_sub_distrib,← mul_sum,← sum_mul,row_z _ (hp i),row_z _ (hq i)]
  ring

lemma accounting (hp : ∀ i, ∑ k, p i k = d) (hq : ∀ i, ∑ k, q i k = d)
    (hs : ∀ i j, levels q r i j = levels q r j i) :
    witnessCost q r = 1 + (∑ i, z (p i) i) + totalEdges p q r := by
  have h := twice_total p hs
  have he₁ : (∑ i, ∑ j, gap q j i) = ∑ i, ∑ j, gap q i j := sum_comm
  have he₂ : (∑ i, ∑ j, cross j i (q j) (p j)) = ∑ i, ∑ j, cross i j (q i) (p i) :=
    sum_comm
  have hG : (∑ i, ∑ j, gap q i j) = ((d:ℝ)+1)*((∑ i, q i i)-d) := by
    have e (i) : (∑ j, gap q i j) = (∑ j, q j j)-d := by
      simp only [gap,baryP,sum_sub_distrib,sum_neg_distrib,hq]
      ring
    simp_rw [e]
    simp [mul_sub]
  have hz : (∑ i, z (q i) i) = (∑ i, q i i) - (d+1:ℝ) := by
    simp [z,sum_sub_distrib]
  have hd (i) : levels q r i i = 0 := by simp [levels,level]
  simp only [edge_eq,← show ∀ i j, levels q r i j = level q i j (r i j) from fun _ _ => rfl,
    sum_sub_distrib,he₁,he₂,hG,row_cross hp hq,hz] at h
  rw [witnessCost,cost_constant _ _ (hq 0) hq]
  simp only [sum_erase_eq_sub (mem_univ _),hd,sub_zero]
  linarith

theorem for_peaks {K S : Set (V d)} (hd : 0 < d) (D : Data K S) (hk : IsCompact K)
    (hp : Peaks S p) (hq : ∀ i, q i ∈ S) (hg : ∀ i j, i ≠ j → 0 < gap q i j)
    (hr : ∀ i j, r i j ∈ S) (hs : ∀ i j, levels q r i j = levels q r j i) :
    witnessCost q r ≤ size (chart '' K) := by
  rw [accounting (p := p) (fun i => D.normal _ (D.sub (hp.mem i)))
    (fun i => D.normal _ (D.sub (hq i))) hs]
  exact packing hd D hk hp hq hg hr

end Hull

end EnclosingTetrahedron.Uniform
