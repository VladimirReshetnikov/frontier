import EnclosingTetrahedron.HullPacking

open Finset Matrix
noncomputable section
namespace EnclosingTetrahedron.Uniform
/-!
# Separating the simplices

For an interior point x, the smallest scale t for which a scaled support
point dominates x in all coordinates is intrinsic. Tight coordinates
separate different faces. On a single ridge, z_i(x)/t orders the cells.
-/
namespace Hull
variable {d : ℕ} {K S : Set (V d)} {i j : Idx d} {x : V d}

def Upper (S : Set (V d)) (t : ℝ) (v : V d) :=
  ∀ (i j : Idx d) (u w h : ℝ), (∀ a ∈ S, u*z a i + w*z a j ≤ h) →
    u*v i + w*v j ≤ t*h

structure Zone (S : Set (V d)) (I : Set (Idx d)) (x : V d) (t : ℝ) : Prop where
  pos : 0 < t
  attain : ∃ v, Upper S t v ∧ (∀ k, z x k ≤ v k) ∧ (∀ k, z x k = v k → k ∈ I)
  best : ∀ s v, Upper S s v → (∀ k, z x k ≤ v k) → t ≤ s ∧
    (s = t → ∀ k ∈ I, z x k = v k)

lemma Zone.unique {I J : Set (Idx d)} {t s : ℝ}
    (h : Zone S I x t) (g : Zone S J x s) : t = s ∧ I = J := by
  obtain ⟨v,hv,he,hI⟩ := h.attain
  obtain ⟨w,hw,hf,hJ⟩ := g.attain
  obtain ⟨h₁,h₂⟩ := h.best _ _ hw hf
  obtain ⟨h₃,h₄⟩ := g.best _ _ hv he
  have e := le_antisymm h₁ h₃
  exact ⟨e,Set.Subset.antisymm (fun k hk => hJ k (h₂ e.symm k hk))
    (fun k hk => hI k (h₄ e k hk))⟩

def slice (S : Set (V d)) (i j : Idx d) (l h : ℝ) (x : V d) :=
  ∃ t, Zone S {i,j} x t ∧ t*l < z x i ∧ z x i < t*h


lemma make_zone {u w h t : ℝ} {v : V d} (hu : 0 < u) (hw : 0 < w) (hh : 0 < h)
    (hh' : ∀ a ∈ S, u*z a i + w*z a j ≤ h)
    (he : u*z x i + w*z x j = t*h)
    (ht : 0 < t) (hv : Upper S t v) (hle : ∀ k, z x k ≤ v k)
    (hlt : ∀ k, z x k = v k → k ∈ ({i,j} : Set (Idx d))) :
    Zone S {i,j} x t := by
  refine ⟨ht,⟨v,hv,hle,hlt⟩,?_⟩
  intro s y hy hy'
  have hb := hy i j u w h hh'
  have hi := mul_le_mul_of_nonneg_left (hy' i) hu.le
  have hj := mul_le_mul_of_nonneg_left (hy' j) hw.le
  refine ⟨le_of_mul_le_mul_right (by linarith : t*h ≤ s*h) hh,?_⟩
  rintro rfl k hk
  rcases Set.mem_insert_iff.mp hk with rfl|hk
  · exact le_antisymm (hy' _) (le_of_mul_le_mul_left (by linarith) hu)
  · obtain rfl : k = j := hk
    exact le_antisymm (hy' _) (le_of_mul_le_mul_left (by linarith) hw)

lemma Zone.exterior {I : Set (Idx d)} {t : ℝ} (h : Zone S I x t) :
    ¬ (∀ i, z x i ≤ 0) := by
  intro hn
  have h₀ : Upper S 0 0 := by intro i j u w c _;simp
  exact h.pos.not_ge (h.best _ _ h₀ hn).1


structure Data (K S : Set (V d)) : Prop where
  normal : Normal K
  conv : Convex ℝ K
  centers : ∀ i, centroid i ∈ K
  sub : S ⊆ K
  finite : S.Finite

variable (D : Data K S)
include D

lemma patch_pack (hne : i ≠ j) {a b : V d} (ha : a ∈ K) (hb : b ∈ K)
    {P : V d → Prop} (hp : ∀ w : V d, (∀ i, 0 < w i) → ∑ i, w i = 1 →
      P (mix (patch i j a b) w)) : Pack K P |cross i j a b| := by
  rw [← patch_det hne a b (D.normal _ ha) (D.normal _ hb)]
  apply pack_simplex D.conv _ _ hp
  intro k
  unfold patch
  split
  · exact ha
  split
  · exact hb
  exact D.centers k

lemma pair_pack (hne : i ≠ j) (a b : V d) (ha : a ∈ S) (hb : b ∈ S)
    (hi : b i < a i) (hj : a j < b j)
    (hs : ∀ y ∈ S, chord i j a b y ≤ cross i j a b) (y : V d) (hy : y ∈ S) :
    Pack K (slice S i j (z b i) (z a i)) (chord i j a b y) := by
  by_cases hn : cross i j a b ≤ 0
  · exact emptyPack ((hs _ hy).trans hn)
  refine Pack.mono (P := slice S i j (z b i) (z a i)) ?_
    (fun _ h => h) ((hs _ hy).trans (le_abs_self _))
  apply patch_pack D hne (D.sub ha) (D.sub hb)
  intro w hw hw'
  let x := mix (patch i j a b) w
  let t := w i + w j
  let v : V d := fun k => w i*z a k + w j*z b k
  have e (k) : z x k = v k - (if k = i ∨ k = j then 0 else w k) :=
    mix_patch hne a b w hw' k
  have ei : z x i = w i*z a i + w j*z b i := by simp [e,v]
  have ej : z x j = w i*z a j + w j*z b j := by simp [e,v]
  have hwi := hw i
  have hwj := hw j
  refine ⟨t,?_,?_,?_⟩
  · apply make_zone (v := v) (sub_pos.mpr hj) (sub_pos.mpr hi) (lt_of_not_ge hn)
    · intro u hu;rw [← chord_eq];exact hs _ hu
    · rw [ei,ej]
      have e₁ := chord_a i j a b
      have e₂ := chord_b i j a b
      rw [chord_eq] at e₁ e₂
      unfold t
      linear_combination w i * e₁ + w j * e₂
    · exact add_pos hwi hwj
    · intro k l u r H h
      unfold v t
      linarith only [mul_le_mul_of_nonneg_left (h _ ha) hwi.le,
        mul_le_mul_of_nonneg_left (h _ hb) hwj.le]
    · intro k; rw [e]; split <;> linarith [hw k]
    · intro k hk;by_contra h
      have hh : ¬ (k = i ∨ k = j) := h
      rw [e,ite_eq_right hh] at hk
      linarith [hw k]
  · rw [ei];unfold t z
    linarith only [mul_lt_mul_of_pos_left hi hwi]
  · rw [ei];unfold t z
    linarith only [mul_lt_mul_of_pos_left hi hwj]


lemma axis_pack (hne : i ≠ j) {a : V d} (ha : a ∈ S) (hm : ∀ b ∈ S, b i ≤ a i) :
    Pack K (fun x => ∃ t, Zone S {i} x t) (z a i) := by
  by_cases hn : z a i ≤ 0
  · exact emptyPack hn
  have e : |cross i j a (centroid j)| = z a i := by
    simp [cross,z,centroid,hne]
    rw [abs_sub_comm,abs_of_pos (lt_of_not_ge hn : 0 < a i - 1)]
  rw [← e]
  apply patch_pack D hne (D.sub ha) (D.centers j)
  intro w hw hw'
  let x := mix (patch i j a (centroid j)) w
  let v : V d := fun k => w i*z a k
  have he (k) : z x k = v k - (if k = i then 0 else w k) := by
    unfold x
    rw [mix_patch hne _ _ _ hw']
    by_cases hk : k = j
    · subst k; simp [v,z,centroid,hne.symm];ring
    simp [v,z,centroid,hk]
  have hh : ∀ b ∈ S, 1*z b i + 1*z b i ≤ z a i + z a i := by
    intro b hb;unfold z;linarith [hm b hb]
  refine ⟨w i,?_⟩
  rw [show ({i} : Set (Idx d)) = {i,i} by simp]
  apply make_zone (v := v) zero_lt_one zero_lt_one (add_pos (lt_of_not_ge hn)
    (lt_of_not_ge hn)) hh
  · rw [he];simp [v];ring
  · exact hw i
  · intro k l u r H h
    unfold v
    linarith only [mul_le_mul_of_nonneg_left (h _ ha) (hw i).le]
  · intro k;rw [he];split <;> linarith [hw k]
  · intro k hk;by_contra h
    simp only [Set.mem_insert_iff,Set.mem_singleton_iff,or_self] at h
    rw [he,ite_eq_right h] at hk
    linarith [hw k]

lemma core_pack (hne : i ≠ j) : Pack K (fun x => ∀ k, z x k ≤ 0) 1 := by
  have h : |cross i j (centroid i) (centroid j)| = 1 := by
    simp [cross,centroid,z,hne,hne.symm]
  rw [← h]
  apply patch_pack D hne (D.centers i) (D.centers j)
  intro w hw hw' k
  rw [mix_patch hne _ _ _ hw']
  by_cases hi : k = i
  · subst k; simp [z,centroid,hne,(hw i).le]
  by_cases hj : k = j
  · subst k; simp [z,centroid,hne.symm,(hw j).le]
  simp [z,centroid,hi,hj,(hw k).le]

end Hull

/-!
# Adding the projected chains

For each unordered pair, split the chain at a point maximizing the
prescribed gap functional. Each side is tested against one fixed point.
-/
namespace Hull
variable {d : ℕ} {S K : Set (V d)} {i j : Idx d}
variable (D : Data K S)
include D

lemma slice_add {l m h u v : ℝ} (hl : l ≤ m) (hh : m ≤ h)
    (hu : Pack K (slice S i j (m-1) (h-1)) u)
    (hv : Pack K (slice S i j (l-1) (m-1)) v) :
    Pack K (slice S i j (l-1) (h-1)) (u+v) := by
  apply hu.add hv D.normal
  · rintro x ⟨t,ht,ha,_⟩ ⟨s,hs,_,hb⟩
    rw [(ht.unique hs).1] at ha
    exact ha.not_ge hb.le
  · rintro x ⟨t,ht,ha,hb⟩
    exact ⟨t,ht,(mul_le_mul_of_nonneg_left (show l-1 ≤ m-1 by linarith) ht.pos.le).trans_lt ha,hb⟩
  · rintro x ⟨t,ht,ha,hb⟩
    exact ⟨t,ht,ha,hb.trans_le (mul_le_mul_of_nonneg_left (show m-1 ≤ h-1 by linarith) ht.pos.le)⟩

lemma chain_pack (hne : i ≠ j) {a b : V d} (ha : Top S i j a)
    (hb : Top S i j b) (hi : b i ≤ a i) (hj : a j ≤ b j) {x : V d} (hx : x ∈ S) :
    Pack K (slice S i j (b i-1) (a i-1)) (chord i j a b x) :=
  chain D.finite (fun l h r => Pack K (slice S i j (l-1) (h-1)) r)
    (fun _ => emptyPack le_rfl) (fun _ _ _ _ _ => slice_add D)
    (pair_pack D hne) ha hb hi hj x hx

omit D in
lemma top_unique {a : V d} (hs : S.Finite) (ha : a ∈ S)
    (h : ∀ b ∈ S, b ≠ a → b i < a i) : Top S i j a := by
  have hf := (hs.sdiff (t := {a})).image (fun b => (b j-a j)/(a i-b i))
  obtain ⟨u,hu⟩ := hf.bddAbove
  apply top_of_support (show 0 < max u 1 from zero_lt_one.trans_le (le_max_right _ _))
    zero_lt_one ha
  intro b hb
  by_cases he : b = a
  · subst b; exact le_rfl
  have h₀ : (b j-a j)/(a i-b i) ≤ u := hu ⟨b,⟨hb,he⟩,rfl⟩
  have h₁ := (div_le_iff₀ (sub_pos.mpr (h b hb he))).mp (h₀.trans (le_max_left u 1))
  linarith

omit D in
lemma Top.flip {a : V d} (h : Top S i j a) : Top S j i a := by
  obtain ⟨ha,u,v,hu,hv,hh⟩ := h
  exact top_of_support hv hu ha (fun x hx => by linarith [hh x hx])

structure Peaks (S : Set (V d)) (p : Arr (d+1)) : Prop where
  mem : ∀ i, p i ∈ S
  strict : ∀ i b, b ∈ S → b ≠ p i → b i < p i i

omit D in
lemma Peaks.max {p : Arr (d+1)} (h : Peaks S p) (i) (b) (hb : b ∈ S) : b i ≤ p i i := by
  by_cases he : b = p i
  · rw [he]
  exact (h.strict i b hb he).le

def edge (p q : Arr (d+1)) (i j : Idx d) (y : V d) :=
  chord i j (p i) y (q i) + chord i j y (p j) (q j)

lemma edge_pack {p q : Arr (d+1)} (hp : Peaks S p) (hq : ∀ i, q i ∈ S)
    (hg : ∀ i j, i ≠ j → 0 < gap q i j) (hne : i ≠ j)
    {y : V d} (hy : y ∈ S) (hm : ∀ x ∈ S, level q i j x ≤ level q i j y) :
    Pack K (fun x => ∃ t, Zone S {i,j} x t) (edge p q i j y) := by
  have hi : Top S i j (p i) := top_unique D.finite (hp.mem i) (hp.strict i)
  have hj : Top S i j (p j) := (top_unique (j := i) D.finite (hp.mem j) (hp.strict j)).flip
  have ht : Top S i j y := top_of_support (hg i j hne) (hg j i hne.symm) hy hm
  have h₁ := hp.max i _ hy
  have h₂ := hp.max j _ hy
  have h₃ := (ht.weak _ hi.1).1 h₁
  have h₄ := (ht.weak _ hj.1).2 h₂
  have h := slice_add D h₄ h₁ (chain_pack D hne hi ht h₁ h₃ (hq i))
    (chain_pack D hne ht hj h₄ h₂ (hq j))
  exact h.mono (fun _ he => ⟨he.choose,he.choose_spec.1⟩) le_rfl

end Hull

end EnclosingTetrahedron.Uniform
