import EnclosingTetrahedron.UniformFrame
import EnclosingTetrahedron.UniformContact

open Finset Matrix
noncomputable section
namespace EnclosingTetrahedron.Uniform
/-!
# Reduction to finite configurations

If the dimension-only bound were to fail, a specific finite list of
points in the coordinate simplex would violate a volume inequality.
There is no approximation or smoothness condition on the original body.
-/
open Simplex MeasureTheory
variable {d : ℕ}

def level (q : Arr (d+1)) (i j : Idx d) (x : Pt (d+1)) :=
  gap q i j * x i + gap q j i * x j

abbrev Choices (d : ℕ) := Idx d → Idx d → Pt (d+1)

def levels (q : Arr (d+1)) (r : Choices d) : Arr (d+1) :=
  fun i j => level q i j (r i j)

def points (q : Arr (d+1)) (r : Choices d) : Set (Pt (d+1)) :=
  Set.range centroid ∪ Set.range q ∪ Set.range (fun p : Idx d × Idx d => r p.1 p.2)

lemma finite_points (q : Arr (d+1)) (r : Choices d) : (points q r).Finite :=
  ((Set.finite_range _).union (Set.finite_range _)).union (Set.finite_range _)

def chart (x : Pt (d+1)) : Pt d := fun i => x i.succ

def hullSize (q : Arr (d+1)) (r : Choices d) :=
  (d.factorial : ℝ) * (volume (chart '' convexHull ℝ (points q r))).toReal

def witnessCost (q : Arr (d+1)) (r : Choices d) := cost (gap q) (levels q r) (q 0)

/-- All tests on the points here are finite. In particular, each chosen
support only has to dominate the values at the listed points. -/
structure Admissible (q : Arr (d+1)) (r : Choices d) : Prop where
  positive : ∀ i j, i ≠ j → 0 < gap q i j
  total : ∀ x ∈ points q r, ∑ i, x i = d
  nonneg : ∀ x ∈ points q r, ∀ i, 0 ≤ x i
  supports : ∀ i j, ∀ x ∈ points q r, level q i j x ≤ levels q r i j

namespace Frame
variable {K : Set (Vec d)} (F : Frame K)

theorem contacts (hd : 0 < d) (hk : IsCompact K) (hc : Convex ℝ K) (i : Idx d) :
    centroid i ∈ F.body :=
  centroid_mem hd (F.compact hk) (F.convex hc) F.opt
    (by rintro _ ⟨x,hx,rfl⟩; exact F.nonneg x hx) F.total_body i

/-- An unconditional finite witness inside any optimal frame. -/
theorem witnesses (hd : 3 ≤ d) (hk : IsCompact K) (hc : Convex ℝ K)
    (hi : (interior K).Nonempty) :
    ∃ (q : Arr (d+1)) (r : Choices d), Admissible q r ∧ points q r ⊆ F.body ∧
      (d:ℝ) * rootGain d ≤ witnessCost q r ∧ hullSize q r ≤ F.H := by
  obtain ⟨q,hq,hp,_,hl⟩ := edge_lower hd (F.compact hk) (F.convex hc) F.total_body
    F.opt (F.feasible_points hi)
  choose r hr hbest using fun i j => (F.compact hk).exists_isMaxOn ⟨q 0,hq 0⟩
    (show Continuous (level q i j) by unfold level; fun_prop).continuousOn
  have hsub : points q r ⊆ F.body := by
    rintro x ((⟨i,rfl⟩|⟨i,rfl⟩)|⟨⟨i,j⟩,rfl⟩)
    · exact F.contacts (by omega) hk hc i
    · exact hq i
    · exact hr i j
  have hn (x) (hx : x ∈ F.body) : ∀ i, 0 ≤ x i := by
    obtain ⟨y,hy,rfl⟩ := hx
    exact F.nonneg _ hy
  refine ⟨q,r,⟨hp,fun x h => F.total_body x (hsub h),fun x h => hn x (hsub h),
    fun i j _ h => hbest i j (hsub h)⟩,hsub,?_,?_⟩
  · have flip (i j : Idx d) (x) : level q i j x = level q j i x := add_comm _ _
    have hle (i j : Idx d) : levels q r i j ≤ levels q r j i := by
      unfold levels
      rw [flip]
      exact hbest j i (hr _ _)
    exact hl _ (fun i j => le_antisymm (hle i j) (hle j i))
      (fun _ hx i j _ => sub_nonneg.mpr (hbest i j hx)) _ (hq 0)
  · have hs : chart '' convexHull ℝ (points q r) ⊆ F.image := by
      rw [F.projection]
      exact Set.image_mono (convexHull_min hsub (F.convex hc))
    have hki : IsCompact F.image := by
      rw [F.projection]
      exact (F.compact hk).image (by fun_prop)
    exact mul_le_mul_of_nonneg_left (measureReal_mono hs hki.measure_lt_top.ne) (by positivity)

end Frame

/-- Only finite configurations in the unit chart need a volume comparison.
A failure would give a counterexample with at most (d+1)(d+3) generators. -/
theorem ratio_of_finite {K : Set (Vec d)} (hd : 3 ≤ d)
    (hk : IsCompact K) (hc : Convex ℝ K) (hi : (interior K).Nonempty)
    (comparison : ∀ (q : Arr (d+1)) (r : Choices d), Admissible q r →
      witnessCost q r ≤ hullSize q r) :
    ratio K ≤ explicitBound d ∧ ratio K < (d:ℝ)^(d-1) := by
  have hd' : 0 < d := by omega
  obtain ⟨F⟩ := exists_frame hd' hk hi
  obtain ⟨q,r,h,_,hl,hu⟩ := F.witnesses hd hk hc hi
  have hH := hl.trans ((comparison q r h).trans hu)
  have hr := (F.ratio_le hk hd').trans (ratio_algebra hd hH)
  exact ⟨hr,hr.trans_lt (beats_classical hd)⟩

end EnclosingTetrahedron.Uniform
