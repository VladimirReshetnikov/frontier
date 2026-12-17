import EnclosingTetrahedron.Normalization

/-!
# The partition estimate in T57, Section 5

This file states the real inequality checked by the optional independent
integer replay. All results that require it take it as an explicit argument.
The six edges are indexed in the order 01, 02, 03, 12, 13, 23.
-/

open MeasureTheory Set
namespace EnclosingTetrahedron.T57
noncomputable section

structure Shape where
  u : ℝ
  v : ℝ
  x : ℝ
  y : ℝ
  z : ℝ

def Shape.M (a : Shape) : Matrix (Fin 3) (Fin 3) ℝ :=
  !![a.u - a.v, a.z, a.y; a.z, a.u + a.v, a.x; a.y, a.x, 3 - 2*a.u]

def Shape.δ (a : Shape) : ℝ := a.M.det

/-- Ordered diagonal, signed box, positive diagonal and principal minors. -/
def Shape.admissible (a : Shape) : Prop :=
  a.u ∈ Icc (0 : ℝ) 1 ∧ a.v ∈ Icc (0 : ℝ) 1 ∧
  a.x ∈ Icc (0 : ℝ) 2 ∧ a.y ∈ Icc (0 : ℝ) 2 ∧ |a.z| ≤ 2 ∧
  a.v < a.u ∧ a.u + a.v ≤ 3 - 2*a.u ∧
  a.x^2 < (a.u + a.v)*(3 - 2*a.u) ∧
  a.y^2 < (a.u - a.v)*(3 - 2*a.u) ∧
  a.z^2 < (a.u - a.v)*(a.u + a.v) ∧ 0 < a.δ

/-- vertP is twice the paper's vertex. Both factors contribute a half. -/
def Shape.p (a : Shape) (i j : Fin 4) : ℝ :=
  (∑ r : Fin 3, ∑ s : Fin 3,
    (vertP j r - vertP i r) * a.M r s * vertP j s) / 4

def edges : Fin 6 → Fin 4 × Fin 4 :=
  ![(0,1), (0,2), (0,3), (1,2), (1,3), (2,3)]

/-- Each block has a member and blocks are named in order of first appearance. -/
def canonical (c : Fin 6 → Fin 4) : Prop :=
  Function.Surjective c ∧ ∀ e j, j < c e → ∃ f, f < e ∧ c f = j

def Shape.coeff (a : Shape) (c : Fin 6 → Fin 4) (g : Fin 3) (i : Fin 4) : ℝ :=
  ∑ e : Fin 6, if c e = g.castSucc then
    (if (edges e).1 = i then a.p i (edges e).2 else 0) +
    (if (edges e).2 = i then a.p i (edges e).1 else 0)
  else 0

/-- In the basis n₁,n₂,n₃ the n₀ coefficient must be subtracted from
each component, since n₀ = −n₁−n₂−n₃. -/
def Shape.relDet (a : Shape) (c : Fin 6 → Fin 4) : ℝ :=
  Matrix.det (Matrix.of fun g k : Fin 3 =>
    a.coeff c g k.succ - a.coeff c g 0)

def Shape.cost (a : Shape) : ℝ := 73 + 9*(2*(1-a.u) + a.x + a.y + 3*|a.z|)

/-- The entire propositional scope of the external computation.
No convex bodies, volumes or final enclosure ratio occur here. -/
def Partition104 : Prop :=
  ∀ a : Shape, a.admissible → ∀ c : Fin 6 → Fin 4, canonical c →
    5 * a.δ ≤ |a.relDet c| → 104 * a.δ ≤ a.cost

/-- T57 Theorem 5.3, the narrowest-box partition budget. The premise on
loss is provided separately by the enclosure analysis of the parent box. -/
theorem reserve_of_partition104 (checked : Partition104)
    (a : Shape) (ha : a.admissible) (c : Fin 6 → Fin 4) (hc : canonical c)
    (hD : 5 * a.δ ≤ |a.relDet c|) (hδ : 7 / 10 < a.δ)
    (loss : ℝ) (hloss : loss ≤ 63 / 16384) :
    (516 / 5 : ℝ) * a.δ < a.cost - loss := by
  linarith only [checked a ha c hc hD, hδ, hloss]

theorem cubic_target :
    ((22119081752 : ℝ) / 22119081575)^3 < 1 + (516 / 5 : ℝ) / 2^32 := by
  norm_num

end
end EnclosingTetrahedron.T57
