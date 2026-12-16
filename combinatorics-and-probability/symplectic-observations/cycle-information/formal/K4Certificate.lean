import Std

/-!
Kernel-checked finite certificate for the K4 Fourier counts.

Edges are ordered 01, 02, 03, 12, 13, 23.  The paper proves that a nonzero
4 by 4 alternating binary matrix has rank two exactly when its Pfaffian
vanishes.  Here that finite predicate, star removal, cycle projection,
and the resulting Walsh energies are checked by Lean's kernel.

This certificate does NOT formalize the general Fourier or limit theorems.
It uses ordinary `decide`, never `native_decide`, with no added axioms or sorries.
The printed dependency audit uses only Lean's standard propositional extensionality.
-/

set_option maxRecDepth 100000
set_option maxHeartbeats 0

namespace K4Certificate

def edges : List (Nat × Nat) := [(0,1), (0,2), (0,3), (1,2), (1,3), (2,3)]
def bit (a i : Nat) : Nat := (a / 2^i) % 2

def pfaffian (a : Nat) : Nat :=
  (bit a 0 * bit a 5 + bit a 1 * bit a 4 + bit a 2 * bit a 3) % 2

def rankTwo (a : Nat) : Bool := (a != 0) && (pfaffian a == 0)

def star (a : Nat) : Bool :=
  (List.range 4).any fun v =>
    (List.range 6).all fun j =>
      bit a j == 0 || (edges[j]!.1 == v || edges[j]!.2 == v)

def degree (a v : Nat) : Nat :=
  ((List.range 6).map fun j =>
    if edges[j]!.1 == v || edges[j]!.2 == v then bit a j else 0).sum

def cycle (a : Nat) : Bool := (List.range 4).all fun v => degree a v % 2 == 0
def active : List Nat := (List.range 64).filter fun a => rankTwo a && !star a
def retained : List Nat := active.filter cycle
def lost : List Nat := active.filter fun a => !cycle a

def walsh (a y : Nat) : Int :=
  if (((List.range 6).map fun i => bit a i * bit y i).sum % 2 == 0) then 1 else -1

def score (freqs : List Nat) (y : Nat) : Int := (freqs.map fun a => walsh a y).sum
def energy (freqs : List Nat) : Int :=
  ((List.range 64).map fun y => score freqs y * score freqs y).sum

theorem rankTwo_count : ((List.range 64).filter rankTwo).length = 35 := by decide
theorem active_count : active.length = 13 := by decide
theorem retained_count : retained.length = 7 := by decide
theorem lost_count : lost.length = 6 := by decide
theorem active_mean_zero : ((List.range 64).map (score active)).sum = 0 := by decide
theorem retained_mean_zero : ((List.range 64).map (score retained)).sum = 0 := by decide
theorem full_energy : energy active = 64 * 13 := by decide
theorem retained_energy : energy retained = 64 * 7 := by decide
theorem lost_energy : energy lost = 64 * 6 := by decide

theorem projection_orthogonal :
  ((List.range 64).map fun y => score retained y * score lost y).sum = 0 := by decide

theorem lost_are_diamonds :
  lost.all (fun a => ((List.range 6).map (bit a)).sum == 5) = true := by decide

end K4Certificate

#print axioms K4Certificate.rankTwo_count
#print axioms K4Certificate.active_count
#print axioms K4Certificate.retained_count
#print axioms K4Certificate.lost_count
#print axioms K4Certificate.active_mean_zero
#print axioms K4Certificate.retained_mean_zero
#print axioms K4Certificate.full_energy
#print axioms K4Certificate.retained_energy
#print axioms K4Certificate.lost_energy
#print axioms K4Certificate.projection_orthogonal
#print axioms K4Certificate.lost_are_diamonds
