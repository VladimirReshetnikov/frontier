import EnclosingTetrahedron.SimplexRows

/-!
# Prisms and cones (T60, Theorem 1.5)

The first coordinate runs from zero to one. For a prism, take the smaller
of the two endpoint slacks in each row. If L is the larger of the positive
and negative vertical masses, at most 1-L remains for these common slacks.
For a cone compare the apex with any point of the base after a shear.
-/

open Finset Matrix
noncomputable section
namespace EnclosingTetrahedron.Simplex
variable {n : ℕ} {K : Set (Vec n)} {D : ℝ}

def join (t : ℝ) (x : Vec n) : Vec (n+1) := Fin.cons t x

def prism (K : Set (Vec n)) : Set (Vec (n+1)) :=
  {y | ∃ t ∈ Set.Icc (0:ℝ) 1, ∃ x ∈ K, y = join t x}

def cone (K : Set (Vec n)) : Set (Vec (n+1)) :=
  {y | ∃ t ∈ Set.Icc (0:ℝ) 1, ∃ x ∈ K, y = join t ((1-t) • x)}

def rate (n : ℕ) : ℝ := (n : ℝ) / (n + 1)
def gain (n : ℕ) : ℝ := (1 - rate n) * rate n ^ n

lemma rate_pos (hn : 0 < n) : 0 < rate n := by unfold rate; positivity

lemma rate_lt (n : ℕ) : rate n < 1 := by
  unfold rate
  rw [div_lt_iff₀ (by positivity)]
  linarith

lemma gain_pos (hn : 0 < n) : 0 < gain n :=
  mul_pos (sub_pos.mpr (rate_lt _)) (pow_pos (rate_pos hn) _)

/-- Weighted AM–GM by Bernoulli, with the zero endpoint included. -/
lemma gain_max (hn : 0 < n) {s : ℝ} (hs : 0 ≤ s) :
    (1-s) * s^n ≤ gain n := by
  have hp := rate_pos hn
  rcases hs.eq_or_lt with h|h
  · rw [← h, zero_pow hn.ne', mul_zero]; exact (gain_pos hn).le
  have e : rate n * (n + 1 : ℝ) = n := div_mul_cancel₀ _ (by positivity)
  have ha := one_add_mul_le_pow (a := rate n / s - 1) (by
    have : 0 < rate n / s := by positivity
    linarith) n
  rw [show 1 + (rate n / s - 1) = rate n / s by ring, div_pow] at ha
  have hb : (n + 1 : ℝ) * (1 - s) ≤ 1 + n * (rate n / s - 1) := by
    have hsq := mul_nonneg (by positivity : 0 ≤ (n + 1 : ℝ)) (sq_nonneg (s - rate n))
    field_simp
    linarith [congrArg (fun u : ℝ => u * s) e, congrArg (fun u : ℝ => u * rate n) e]
  have hc := (le_div_iff₀ (pow_pos h n)).mp (hb.trans ha)
  apply le_of_mul_le_mul_left _ (by positivity : 0 < (n+1:ℝ))
  unfold gain
  rw [← mul_assoc, ← mul_assoc, show (n+1:ℝ) * (1-rate n) = 1 by linarith, one_mul]
  exact hc

def horiz (M : Mat (n+1) (n+1)) : Mat (n+1) n := M.submatrix id Fin.succ

lemma split_val (M : Mat (n+1) (n+1)) (b : Vec (n+1)) (x : Vec n) (i : Fin (n+1))
    (t : ℝ) : val M b (join t x) i = val (horiz M) b x i + M i 0 * t := by
  unfold val
  rw [Fin.sum_univ_succ]
  simp [join, horiz]
  ring

lemma split_col (M : Mat (n+1) (n+1)) {p q : Vec (n+1)}
    (he : ∀ i, p i - q i = M i 0) : col (p-q) (horiz M) = M := by
  ext i j
  cases j using Fin.cases <;> simp [col, horiz, he]

/-- The apex need not lie above the base. Use any bottom point and shear
the vertical column by the difference of the endpoint coordinates. -/
theorem Bound.cone (h : Bound K D) (hD : 0 ≤ D) (hk : K.Nonempty) :
    Bound (cone K) D := by
  intro M b hf
  obtain ⟨x,hx⟩ := hk
  have base : Fits K (horiz M) b 1 := by
    intro y hy
    have := hf (join 0 y) ⟨0, ⟨le_rfl, zero_le_one⟩, y, hy, by simp⟩
    simpa only [split_val, mul_zero, add_zero] using this
  let p := val M b (join 1 (0 : Vec n))
  let q := val (horiz M) b x
  have ha := hf (join 1 (0 : Vec n)) ⟨1, ⟨zero_le_one, le_rfl⟩, x, hx, by simp⟩
  have hb := base x hx
  have eq : col (p-q) (horiz M) =
      M.updateCol 0 (fun i => ∑ j, (join 1 (-x) j) • M i j) := by
    ext i j
    cases j using Fin.cases with
    | zero =>
      simp only [col, of_apply, Fin.cons_zero, Pi.sub_apply, Matrix.updateCol_apply, ite_true,
        p, q, split_val, smul_eq_mul]
      rw [Fin.sum_univ_succ]
      simp [val, join, horiz, mul_comm, sum_neg_distrib]
      ring
    | succ j => simp [col, horiz]
  have hh := vertical h hD zero_le_one base (p := p) (q := q) ha.1 hb.1 ha.2 hb.2
  rw [eq, det_updateCol_sum] at hh
  simpa [join] using hh

theorem Bound.prism (h : Bound K D) (hD : 0 ≤ D) (hk : K.Nonempty) (hn : 0 < n) :
    Bound (prism K) (gain n * D) := by
  intro M b hf
  let p := fun i => max (M i 0) 0
  let q := fun i => max (-M i 0) 0
  let L := max (∑ i, p i) (∑ i, q i)
  have eq (i) : p i - q i = M i 0 := by
    unfold p q
    rcases le_total (M i 0) 0 with hi|hi
    · rw [max_eq_right hi, max_eq_left (neg_nonneg.mpr hi)]; ring
    · rw [max_eq_left hi, max_eq_right (neg_nonpos.mpr hi)]; ring
  have base : Fits K (horiz M) (b-q) (1-L) := by
    intro x hx
    have bot := hf (join 0 x) ⟨0, ⟨le_rfl, zero_le_one⟩, x, hx, rfl⟩
    have top := hf (join 1 x) ⟨1, ⟨zero_le_one, le_rfl⟩, x, hx, rfl⟩
    have e₀ (i) : val M b (join 0 x) i = val (horiz M) (b-q) x i + q i := by
      rw [split_val]; simp only [val, Pi.sub_apply]; ring
    have e₁ (i) : val M b (join 1 x) i = val (horiz M) (b-q) x i + p i := by
      rw [split_val]; simp only [val, Pi.sub_apply]; linarith [eq i]
    simp only [e₀, sum_add_distrib] at bot
    simp only [e₁, sum_add_distrib] at top
    refine ⟨fun i => ?_, le_sub_iff_add_le.mpr ?_⟩
    · rcases le_total (M i 0) 0 with hi|hi
      · simpa [p, max_eq_right hi] using top.1 i
      · simpa [q, max_eq_right (neg_nonpos.mpr hi)] using bot.1 i
    · unfold L
      rw [add_max]
      exact max_le top.2 bot.2
  obtain ⟨x,hx⟩ := hk
  have hw := (sum_nonneg fun i _ => (base x hx).1 i).trans (base x hx).2
  have hh := vertical h hD hw base (p := p) (q := q) (L := L)
    (fun _ => le_max_right _ _) (fun _ => le_max_right _ _) (le_max_left _ _) (le_max_right _ _)
  rw [split_col M eq, ← mul_assoc] at hh
  have hi := gain_max hn hw
  rw [sub_sub_cancel] at hi
  exact hh.trans (mul_le_mul_of_nonneg_right hi hD)

/-- A block triangular affine map. Its first row charges only the new
coordinate. The lower rows may tilt independently. -/
def liftMat (r s : ℝ) (c : Vec n) (A : Mat n n) : Mat (n+1) (n+1) :=
  Matrix.of (Fin.cons (α := fun _ => Vec (n+1)) (join r 0)
    fun i => join (c i) (s • A i))

lemma lift_det (r s : ℝ) (c : Vec n) (A : Mat n n) :
    (liftMat r s c A).det = r * (s^n * A.det) := by
  rw [det_succ_row_zero, sum_eq_single 0]
  · have eq : (liftMat r s c A).submatrix Fin.succ (0 : Fin (n+1)).succAbove = s • A := by
      ext; simp [liftMat, join]
    rw [eq, det_smul, Fintype.card_fin]
    simp [liftMat, join]
  · intro j _ hj
    cases j using Fin.cases
    · contradiction
    · simp [liftMat, join]
  · simp

lemma lift_zero (r s : ℝ) (c b : Vec n) (A : Mat n n) (t : ℝ) (x : Vec n) :
    val (liftMat r s c A) (join 0 (s • b)) (join t x) 0 = r * t := by
  simp [val, Fin.sum_univ_succ, join, liftMat]

lemma lift_succ (r s : ℝ) (c b : Vec n) (A : Mat n n) (t : ℝ) (x : Vec n) (i : Fin n) :
    val (liftMat r s c A) (join 0 (s • b)) (join t x) i.succ =
      c i * t + s * val A b x i := by
  simp [val, Fin.sum_univ_succ, join, liftMat, mul_add, mul_sum, mul_assoc]
  ring

theorem lift_prism (hn : 0 < n) {A : Mat n n} {b : Vec n} (hf : Fits K A b 1) :
    ∃ (M : Mat (n+1) (n+1)) (b' : Vec (n+1)), Fits (prism K) M b' 1 ∧ |M.det| = gain n * |A.det| := by
  have hs := rate_pos hn
  have hr := sub_pos.mpr (rate_lt n)
  refine ⟨liftMat (1-rate n) (rate n) 0 A, join 0 (rate n • b), ?_, ?_⟩
  · rintro _ ⟨t, ⟨ht, ht'⟩, x, hx, rfl⟩
    obtain ⟨hp, hu⟩ := hf x hx
    constructor
    · intro i
      cases i using Fin.cases with
      | zero => rw [lift_zero]; exact mul_nonneg hr.le ht
      | succ i => rw [lift_succ]; simpa using mul_nonneg hs.le (hp i)
    · rw [Fin.sum_univ_succ, lift_zero]
      simp only [lift_succ, Pi.zero_apply, zero_mul, zero_add, ← mul_sum]
      linarith [mul_le_mul_of_nonneg_left ht' hr.le, mul_le_mul_of_nonneg_left hu hs.le]
  · rw [lift_det, ← mul_assoc, abs_mul, show (1 - rate n) * rate n ^ n = gain n from rfl, abs_of_pos (gain_pos hn)]

theorem lift_cone {A : Mat n n} {b : Vec n} (hf : Fits K A b 1) :
    ∃ (M : Mat (n+1) (n+1)) (b' : Vec (n+1)), Fits (cone K) M b' 1 ∧ |M.det| = |A.det| := by
  refine ⟨liftMat 1 1 (-b) A, join 0 ((1:ℝ) • b), ?_, by simp [lift_det]⟩
  rintro _ ⟨t, ⟨ht, ht'⟩, x, hx, rfl⟩
  obtain ⟨hp, hu⟩ := hf x hx
  have eq (i : Fin n) :
      val (liftMat 1 1 (-b) A) (join 0 ((1:ℝ) • b)) (join t ((1-t) • x)) i.succ =
      (1-t) * val A b x i := by
    rw [lift_succ]
    simp only [val, Pi.smul_apply, smul_eq_mul, Pi.neg_apply, one_mul, mul_add, mul_sum]
    have hh : ∑ k, A i k * ((1-t) * x k) = ∑ k, (1-t) * (A i k * x k) := by
      apply sum_congr rfl; intros; ring
    rw [hh]; ring
  constructor
  · intro i
    cases i using Fin.cases with
    | zero => rw [lift_zero, one_mul]; exact ht
    | succ i => rw [eq]; exact mul_nonneg (sub_nonneg.mpr ht') (hp i)
  · rw [Fin.sum_univ_succ, lift_zero]
    simp only [eq, ← mul_sum]
    linarith [mul_le_mul_of_nonneg_left hu (sub_nonneg.mpr ht')]

end EnclosingTetrahedron.Simplex
