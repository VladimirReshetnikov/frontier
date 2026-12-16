import IPRADerivations.AnalyticNumberTheory.GRH.Completion.GridCoverSchema

/-!
# Horizontal row schemas in the format consumed by StripGridFinal

Research companion, revision 161683ec208cf08df64e35d3e159e0d74dd7407f.

STATUS: uncompiled candidate proof terms. No axioms or sorry are introduced.
The only work done here is bounded-quantifier interchange. In particular,
`rowsLower` is an analytic hypothesis, not something proved by this file.
The required induction along a row still has to be built separately.
-/

set_option autoImplicit false

namespace LeanProofs.IPRA.AnalyticNumberTheory.GRH.HorizontalGridAdapter

open_ipra
open LeanProofs.IPRA.Analysis
open GaussianRationalHorner (evaluate)
open GaussianRationalLowerBounds (lower)
open QuadraticRightBoxGrid (centeredVertex)
open ChangedLevelGridMesh (subst_centeredVertex)
open VerticalSegmentVertex (mirrorVertex subst_mirrorVertex)
open MarginFamilyCharacterMargin (characterTable)
open GridCoverSchema (gridLower gridLowerMirror columnLower columnLowerMirror
  gridMargin gridMarginMirror)

variable {n : Nat} {Γ : List (Fm PTm n)}

/-- One horizontal row, with both column bounds explicit. -/
def rowLower (P J S lo hi m D j : PTm n) : Fm PTm n :=
  .all (le (Syn.shift lo) (var 0) ⟶ le (var 0) (Syn.shift hi) ⟶
    lower (evaluate (Syn.shift P)
      (centeredVertex (Syn.shift J) (Syn.shift S) zero (var 0) (Syn.shift j)))
      (Syn.shift m) (Syn.shift D))
ipra_subst rowLower [Syn.subst_shift, Syn.shift_subst, subst_centeredVertex]

def rowLowerMirror (P J S lo hi m D j : PTm n) : Fm PTm n :=
  .all (le (Syn.shift lo) (var 0) ⟶ le (var 0) (Syn.shift hi) ⟶
    lower (evaluate (Syn.shift P)
      (mirrorVertex (Syn.shift J) (Syn.shift S) (var 0) (Syn.shift j)))
      (Syn.shift m) (Syn.shift D))
ipra_subst rowLowerMirror [Syn.subst_shift, Syn.shift_subst, subst_mirrorVertex]

/-- Rows are quantified before columns. The grid interface uses the reverse order. -/
def rowsLower (P J S lo hi Nj m D : PTm n) : Fm PTm n :=
  .all (le (var 0) (Syn.shift Nj) ⟶
    rowLower (Syn.shift P) (Syn.shift J) (Syn.shift S) (Syn.shift lo)
      (Syn.shift hi) (Syn.shift m) (Syn.shift D) (var 0))
ipra_subst rowsLower [Syn.subst_shift, Syn.shift_subst]

def rowsLowerMirror (P J S lo hi Nj m D : PTm n) : Fm PTm n :=
  .all (le (var 0) (Syn.shift Nj) ⟶
    rowLowerMirror (Syn.shift P) (Syn.shift J) (Syn.shift S) (Syn.shift lo)
      (Syn.shift hi) (Syn.shift m) (Syn.shift D) (var 0))
ipra_subst rowsLowerMirror [Syn.subst_shift, Syn.shift_subst]

theorem row_at {P J S lo hi m D j i : PTm n}
    (H : Γ ⊢[PRAAx] rowLower P J S lo hi m D j)
    (hlo : Γ ⊢[PRAAx] le lo i) (hhi : Γ ⊢[PRAAx] le i hi) :
    Γ ⊢[PRAAx] lower (evaluate P (centeredVertex J S zero i j)) m D := by
  ipra_elim H at i with [hlo, hhi] using [rowLower]

theorem row_mirror_at {P J S lo hi m D j i : PTm n}
    (H : Γ ⊢[PRAAx] rowLowerMirror P J S lo hi m D j)
    (hlo : Γ ⊢[PRAAx] le lo i) (hhi : Γ ⊢[PRAAx] le i hi) :
    Γ ⊢[PRAAx] lower (evaluate P (mirrorVertex J S i j)) m D := by
  ipra_elim H at i with [hlo, hhi] using [rowLowerMirror]

theorem rows_at {P J S lo hi Nj m D j : PTm n}
    (H : Γ ⊢[PRAAx] rowsLower P J S lo hi Nj m D)
    (hj : Γ ⊢[PRAAx] le j Nj) :
    Γ ⊢[PRAAx] rowLower P J S lo hi m D j := by
  ipra_elim H at j with [hj] using [rowsLower]

theorem rows_mirror_at {P J S lo hi Nj m D j : PTm n}
    (H : Γ ⊢[PRAAx] rowsLowerMirror P J S lo hi Nj m D)
    (hj : Γ ⊢[PRAAx] le j Nj) :
    Γ ⊢[PRAAx] rowLowerMirror P J S lo hi m D j := by
  ipra_elim H at j with [hj] using [rowsLowerMirror]

theorem grid_of_horizontal_rows {P J S lo hi Nj m D : PTm n}
    (H : Γ ⊢[PRAAx] rowsLower P J S lo hi Nj m D) :
    Γ ⊢[PRAAx] gridLower P J S lo hi Nj m D := by
  unfold gridLower
  ipra_enter [hlo, hhi] with [H]
  unfold columnLower
  ipra_enter [hj] with [H, hlo, hhi]
  exact row_at (rows_at H hj) hlo hhi

theorem grid_mirror_of_horizontal_rows {P J S lo hi Nj m D : PTm n}
    (H : Γ ⊢[PRAAx] rowsLowerMirror P J S lo hi Nj m D) :
    Γ ⊢[PRAAx] gridLowerMirror P J S lo hi Nj m D := by
  unfold gridLowerMirror
  ipra_enter [hlo, hhi] with [H]
  unfold columnLowerMirror
  ipra_enter [hj] with [H, hlo, hhi]
  exact row_mirror_at (rows_mirror_at H hj) hlo hhi

theorem grid_margin_of_horizontal_rows {q J κ kp S lo hi Nj m D : PTm n}
    (H : Γ ⊢[PRAAx] rowsLower (characterTable q J κ kp) J S lo hi Nj m D) :
    Γ ⊢[PRAAx] gridMargin q J κ kp S lo hi Nj m D :=
  grid_of_horizontal_rows H

theorem grid_margin_mirror_of_horizontal_rows {q J κ kp S lo hi Nj m D : PTm n}
    (H : Γ ⊢[PRAAx] rowsLowerMirror (characterTable q J κ kp) J S lo hi Nj m D) :
    Γ ⊢[PRAAx] gridMarginMirror q J κ kp S lo hi Nj m D :=
  grid_mirror_of_horizontal_rows H

#print axioms grid_of_horizontal_rows
#print axioms grid_mirror_of_horizontal_rows
#print axioms grid_margin_of_horizontal_rows
#print axioms grid_margin_mirror_of_horizontal_rows

end LeanProofs.IPRA.AnalyticNumberTheory.GRH.HorizontalGridAdapter
