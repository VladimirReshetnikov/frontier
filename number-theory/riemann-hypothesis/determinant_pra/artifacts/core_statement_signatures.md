# Source statements in the curated core graph

Commit: `161683ec208cf08df64e35d3e159e0d74dd7407f`.

Curated source-statement slice for the main determinant comparison; not a kernel dependency extraction and not a complete transitive theorem graph.

i = the displayed bounded finite arithmetic/linear-algebra consequence once its coefficient packet is supplied; ii = an explicitly bounded elementary analytic consequence with a rational interval route; iii = witness/normalization/global analytic production needing an additional finite presentation or bound. A source theorem with arbitrary complex or adelic operands is not claimed literally to be a PRA formula. representation_note and finite_consequence record the required replacement. No classification proves PRA-provability, impossibility, or primitive-recursive witness extraction.

## R00: `star_inequality`

Source: [grh/Lean/grh/src/New/Reduction/MainInequality.lean:85](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/MainInequality.lean#L85). Class **(iii)**.

```lean
theorem star_inequality {P : Parameters} (D : Data P) :
    D.m * D.totalRemainder ≤ 11 * (D.f * D.a * D.logB ^ 4) := by
```

Principal dependencies: R01, R02, R03, R04, R05, R06, R07, R08.

**Finite consequence.** For the selected admissible parameter tuple, m*rem <= 11*L as stated. Constant ten follows either by retaining H>=9L in the unrounded codimension comparison, or by the documented sharpened lower-form allowance 2*b<=L with a rounding margin.

**Bounds.** Final comparison is bounded arithmetic; the production of Data, forms, twists and height witnesses is not an extracted primitive-recursive construction.

**Qualification.** The abstract real-valued theorem is not an iPRA judgment. Local arithmetic cancellation is separately proved in constant_ten.md.

## R01: `enough_forms`

Source: [grh/Lean/grh/src/New/Reduction/ShortAndEnough.lean:312](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/ShortAndEnough.lean#L312). Class **(iii)**.

```lean
theorem enough_forms :
    0 < D.targetDim ∧ ∃ t : Finset D.chosenGL,
      #t * finrank ℂ D.ramifiedSourceForms ≤ 3 * D.targetDim * D.logB ∧
      ((1 : ℝ) - (2 * D.x₁ ^ 2 * D.b + 1)⁻¹) * D.targetDim ≤
        finrank ℂ ↥(⨆ s ∈ t, (D.projectedPoincare s).range) := by
```

Principal dependencies: R11, R13, R28.

**Finite consequence.** Supply a finite selected translate set t and exact integer ranks s,v,r with 1<=r<=v, K*(v-r)<=v, and |t|*s*logDen<=3*v*logNum.

**Bounds.** Reference provides count 3*v*log b and codimension v/K, K=2*x1^2*b+1; explicit matrix codes and certified ranks are required.

**Qualification.** Only the bounded greedy rank sequence is needed, not IsSpread for every subspace.

## R02: `span_short_integralRamified_eq_top`

Source: [grh/Lean/grh/src/New/Reduction/ShortAndEnough.lean:183](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/ShortAndEnough.lean#L183). Class **(iii)**.

```lean
theorem span_short_integralRamified_eq_top :
    span ℂ {φ ∈ D.integralRamified | ∀ (s : D.chosenGL) (σ : ℂ ≃+* ℂ),
      (D.Θ 1 (D.projectedPoincare s φ)).normSqAt σ ≤
        exp (D.mainAmount - D.m * D.totalRemainder + D.f * D.a * D.logB ^ 4 + 2 * D.gainBudget)} = ⊤ := by
```

Principal dependencies: R22, R23, R24, R25, R07.

**Finite consequence.** A finite spanning family of coded source columns with integrality certificates and squared-norm upper bound exp(H-m*rem+L+2G).

**Bounds.** Numerical norm exponent is explicit; coefficient-field presentations, exact spans, and finite local certificates are not supplied here.

## R03: `indexLe_projectedPoincare`

Source: [grh/Lean/grh/src/New/Reduction/ShortAndEnough.lean:297](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/ShortAndEnough.lean#L297). Class **(iii)**.

```lean
theorem indexLe_projectedPoincare (t : Finset D.chosenGL) {n : ℕ} {y : Fin n → D.targetForms}
    (hy : ∀ i : Fin n, ∃ s ∈ t, y i ∈ D.projectedPoincare s '' D.integralRamified) :
    D.targetLattice.IndexLe y (#t * finrank ℂ D.ramifiedSourceForms * D.errorUnit) D.gainExponent := by
```

Principal dependencies: R27, R41.

**Finite consequence.** For the selected finite family, aggregate local carrying matrices at a bounded prime list; the sum of logarithmic determinant losses is <= |t|*s*errorUnit.

**Bounds.** The factor |t|*s is explicit; IndexLe quantifies over all PrimePadicIso and does not itself bound witness matrices or prime support.

## R04: `integral_forms_long`

Source: [grh/Lean/grh/src/New/Determinant/Twist/LongForms.lean:140](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Determinant/Twist/LongForms.lean#L140). Class **(iii)**.

```lean
theorem integral_forms_long {n : ℕ} {y : Fin n → D.targetForms} {δ c : ℝ}
    (hy : LinearIndependent ℂ y) (hn : ((1 : ℝ) - (2 * D.x₁ ^ 2 * D.b + 1)⁻¹) * D.targetDim ≤ n)
    {k : ℕ → ℤ} {g : ℝ} (hδ : D.targetLattice.IndexLe y δ k)
    (hg : ∀ᶠ M : ℕ in atTop, g ≤ ∑ p ∈ range M with p.Prime, (k p : ℝ) * log p)
    (hc : D.targetLattice.CovolumeLe y c) :
    D.targetDim * (D.mainAmount - 3 * (D.f * D.a * D.logB ^ 4)) + 2 * n * g ≤ c + 2 * δ := by
```

Principal dependencies: R30, R31, R32, R33, R34, R42.

**Finite consequence.** With the same coded determinant, gain and index witnesses, v*(H-L-2b)+2*r*G<=c+2*delta; source publishes the weaker H-3L version.

**Bounds.** Completion cost <=v*b is explicit; bounded algebraic witnesses for height/product formula are missing.

**Qualification.** Strengthen to H-2L using 2b<=L; see constant_ten.md.

## R05: `covolumeLe_of_normSqAt_le`

Source: [grh/Lean/grh/src/New/Reduction/Lattices/TwistedLattice.lean:320](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/Lattices/TwistedLattice.lean#L320). Class **(i)**.

```lean
lemma covolumeLe_of_normSqAt_le {n : ℕ} {z : Fin n → V} {h : ℝ}
    (hz : ∀ (i : Fin n) (σ : ℂ ≃+* ℂ), L.normSqAt (z i) σ ≤ exp h) :
    L.CovolumeLe z (n * h) :=
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** Finite Hadamard bound: for a coded Hermitian Gram matrix of r selected columns, det Gram <= product of certified squared column norms.

**Bounds.** Finite determinant expansion and rational norm intervals are sufficient; no unbounded search is needed once entries are supplied.

**Qualification.** Class i is the finite-matrix consequence. The source universally quantifies complex conjugates; the coefficient packet must enumerate the needed algebraic embeddings.

## R06: `star_inequality: selected independent family`

Source: [grh/Lean/grh/src/New/Reduction/MainInequality.lean:101](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/MainInequality.lean#L101). Class **(i)**.

```lean
  obtain ⟨n, y, h_indep, h_many, hy⟩ : ∃ (n : ℕ) (y : Fin n → D.targetForms),
      LinearIndependent ℂ y ∧ ((1 : ℝ) - (2 * D.x₁ ^ 2 * D.b + 1)⁻¹) * D.targetDim ≤ n ∧
      ∀ i : Fin n, ∃ g ∈ t, y i ∈ D.projectedPoincare g '' short := by
    let images : Set D.targetForms := ⋃ g ∈ t, D.projectedPoincare g '' short
    have span_eq : span ℂ images = ⨆ g ∈ t, (D.projectedPoincare g).range := by
      simp only [images, span_iUnion₂, span_image, h_span, Submodule.map_top]
    obtain ⟨y, hy_mem, -, h_indep⟩ := exists_fun_fin_finrank_span_eq ℂ images
    refine ⟨finrank ℂ (span ℂ images), y, h_indep, by rwa [span_eq], fun i ↦ ?_⟩
    simpa only [images, Set.mem_iUnion, exists_prop] using hy_mem i
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** Given an explicit finite list of translated short source columns, choose a maximal independent subfamily by bounded exact minor tests; its cardinality equals the rank of their span.

**Bounds.** Search over at most the supplied number of columns; exact minors are decidable in a supplied algebraic field.

**Qualification.** The proof calls the general theorem exists_fun_fin_finrank_span_eq on an arbitrary spanning set. A bounded finite list of short columns is an extra representation obligation.

## R07: `eventually_gainBudget_le`

Source: [grh/Lean/grh/src/New/Reduction/ShortAndEnough.lean:100](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/ShortAndEnough.lean#L100). Class **(ii)**.

```lean
lemma eventually_gainBudget_le : ∀ᶠ M : ℕ in atTop,
    D.gainBudget ≤ ∑ l ∈ range M with l.Prime, (D.gainExponent l : ℝ) * log l := by
```

Principal dependencies: R43, R44.

**Finite consequence.** For every M>=1+max(ceil(x1),N), G<=sum_{p<M,prime} floor(gain_p-allowedLoss_p)*log p.

**Bounds.** Gain support is explicitly smallNonsplitPrimes union {N}. Replace the proof's finite-set bound by the displayed bound; finite logs have elementary rational interval approximations.

**Qualification.** This eventual statement is harmless after finite support is used; it is not the same issue as unbounded height-prime support.

## R08: `mainAmount_nonneg`

Source: [grh/Lean/grh/src/New/Reduction/PrimeSums.lean:295](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/PrimeSums.lean#L295). Class **(ii)**.

```lean
lemma mainAmount_nonneg : 0 ≤ D.mainAmount := le_trans (by positivity) D.le_mainAmount
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** The signed rational encoding H has a certified nonnegative value, using the stronger reference lower bound x^4*f*a<=mainAmount.

**Bounds.** Finite prime sums and explicit size inequalities suffice after period/log constants have names; those names are not constructed by this lemma.

## R09: `Data.signed_primeRemainder_bound`

Source: [grh/Lean/grh/src/New/Reduction/OneSidedBound.lean:38](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/OneSidedBound.lean#L38). Class **(i)**.

```lean
lemma Data.signed_primeRemainder_bound {P : Parameters} (D : Data P) {C : ℝ}
    (h_main : D.m * D.totalRemainder ≤ C * (D.f * D.a * D.logB ^ 4)) :
    primeRemainder P.d P.q₀ D.x - primeRemainder P.d P.q₀ D.x₁ +
      (#D.aPlaces : ℝ) / #D.bPlaces * primeRemainder P.d 1 D.x₁ ≤
      C * P.q₀.totient * ((#D.aPlaces : ℝ) / #D.bPlaces) * D.logB ^ 4 / D.m := by
```

Principal dependencies: R10, R00.

**Finite consequence.** For positive m,a,u and c=|aPlaces|, u=|bPlaces|, clear denominators in m*(R_q(x)-R_q(x1)+(c/u)*R_1(x1))<=C*phi(q)*(c/u)*logB^4.

**Bounds.** A finite rational ring identity once both sides are the same named remainders; source takes arbitrary C.

**Qualification.** The concrete numerator equality with leftAmount/rightAmount requires a separate exact coding bridge, not identification by notation.

## R10: `totalRemainder_eq`

Source: [grh/Lean/grh/src/New/Reduction/PrimeSums.lean:177](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/PrimeSums.lean#L177). Class **(ii)**.

```lean
lemma totalRemainder_eq :
    D.totalRemainder =
      D.a * (#D.bPlaces * (primeRemainder P.d P.q₀ D.x - primeRemainder P.d P.q₀ D.x₁) +
        #D.aPlaces * primeRemainder P.d 1 D.x₁) := by
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** rem=a*(u*(R_q(x)-R_q(x1))+c*R_1(x1)); after denominator clearing this is a finite equality of signed natural numerators.

**Bounds.** Prime sums have explicit finite cutoff. Equality of the analytic centering constants with the existing PRA names must be supplied.

**Qualification.** The class is finite sum/logarithmic bookkeeping conditional on the name bridges.

## R11: `isSpread_goodPoincare`

Source: [grh/Lean/grh/src/New/Spanning/SecondMoment/SpanningTheorem.lean:339](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Spanning/SecondMoment/SpanningTheorem.lean#L339). Class **(iii)**.

```lean
theorem isSpread_goodPoincare : IsSpread D.goodPoincare (3 / 2 * (8 * D.b ^ 2)⁻¹) := by
```

Principal dependencies: R12, R14, R15.

**Finite consequence.** At each generated greedy stage, provide a translate s_j and the exact preimage rank q_j; after source restriction: 32*K*v*q_j <= (16*K*(v+r_j)+3*v)*sourceRank.

**Bounds.** The numerical error 3/(16*b^2) is explicit; exact Poincare matrices, ranks and the necessary approximation separation are not constructed.

**Qualification.** The universal statement over all complex subspaces is stronger than the finite sequence needed downstream.

## R12: `isSpread_of_second_moment`

Source: [grh/Lean/grh/src/New/Spanning/SecondMoment/FewTranslates.lean:342](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Spanning/SecondMoment/FewTranslates.lean#L342). Class **(i)**.

```lean
theorem isSpread_of_second_moment [Fintype Γ]
    (hρ : ∀ (s : Γ) (x y : T), ⟪ρ s x, ρ s y⟫_ℂ = ⟪x, y⟫_ℂ) {pr₀ : T →ₗ[ℂ] T}
    (hpr₀ : pr₀.IsSymmetricProjection) (h_comm : ∀ s : Γ, Commute pr₀ (ρ s)) {B : S →ₗ[ℂ] T}
    {ε : ℝ} (hε : 0 ≤ ε) (h_isom : IsNearIsometry (pr₀ ∘ₗ B) ε)
    (h_moment : finrank ℂ (range pr₀) * ∑ s : Γ, hilbertSchmidtNorm (B.adjoint ∘ₗ ρ s ∘ₗ B) ^ 2 ≤
      Fintype.card Γ * ((1 + ε) * finrank ℂ S ^ 2)) :
    IsSpread (fun s : Γ ↦ pr₀.rangeRestrict ∘ₗ ρ s ∘ₗ B) (3 / 2 * ε) := by
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** For finite exact matrices of a unitary group action, a commuting self-adjoint projector P, a near-isometry certificate and a second-moment certificate, bounded search over the group finds a translate with the specified preimage-rank bound.

**Bounds.** Finite sums, Cauchy-Schwarz, rank-nullity and a finite average are the operative proof; exact input/rank certificates are still needed.

**Qualification.** Do not infer exact rank from numerical approximations without a determinant separation bound.

## R13: `IsSpread.exists_few_le_finrank_iSup_range`

Source: [grh/Lean/grh/src/New/Spanning/SecondMoment/FewTranslates.lean:502](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Spanning/SecondMoment/FewTranslates.lean#L502). Class **(ii)**.

```lean
theorem IsSpread.exists_few_le_finrank_iSup_range [Nontrivial V] (h_spread : IsSpread B (3 / 2 * ε))
    (hW : 0 < finrank ℂ W) (hε : 0 < ε) (hε_lt : ε < 1 / 16) :
    ∃ t : Finset Θ,
      #t * finrank ℂ V ≤ 5 / 2 * (1 + log (16 * ε)⁻¹) * finrank ℂ W ∧
      (1 - 16 * ε) * finrank ℂ W ≤ finrank ℂ ↥(⨆ s ∈ t, range (B s)) := by
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** Greedy iteration for at most ceil(log(K)/rate), rate=2*sourceRank/(5*v), yields missing rank<=v/K and count*sourceRank <=(5/2)*(1+log K)*v.

**Bounds.** An explicit rate and stopping formula are in the source; rational upper logarithm bounds or the existing SpreadDecayLog format remove real ceilings.

**Qualification.** Only rank-sequence premises at the generated stages are needed.

## R14: `isNearIsometry_e₀_comp_scaledPoincare`

Source: [grh/Lean/grh/src/New/Spanning/SecondMoment/SpanningTheorem.lean:257](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Spanning/SecondMoment/SpanningTheorem.lean#L257). Class **(iii)**.

```lean
theorem isNearIsometry_e₀_comp_scaledPoincare :
    IsNearIsometry ((D.principalRep (D.spaceY 0)).asAlgebraHom D.e₀ ∘ₗ D.scaledPoincare)
      (5 * (D.b ^ 4)⁻¹) := by
```

Principal dependencies: R18, R17, R20.

**Finite consequence.** For each required preimage subspace U, the coded Gram quadratic form of e0*P on U has Hilbert-Schmidt square >=rank(U)-5*b^-4*sourceDim.

**Bounds.** Explicit final error 5*b^-4; no finite truncation modulus for constructing P is provided at this interface.

## R15: `targetDim_mul_sum_hilbertSchmidtNorm_sq_le`

Source: [grh/Lean/grh/src/New/Spanning/SecondMoment/SpanningTheorem.lean:288](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Spanning/SecondMoment/SpanningTheorem.lean#L288). Class **(iii)**.

```lean
lemma targetDim_mul_sum_hilbertSchmidtNorm_sq_le [Fintype D.chosenGL] :
    D.targetDim * ∑ s : D.chosenGL,
        hilbertSchmidtNorm (D.scaledPoincare.adjoint ∘ₗ D.principalRep (D.spaceY 0) s ∘ₗ
          D.scaledPoincare) ^ 2 ≤
      card D.chosenGL * ((1 + 9 / D.b ^ 4) * D.filling.sourceDim ^ 2) := by
```

Principal dependencies: R16, R19.

**Finite consequence.** v*sum_{g in G} ||P^*rho(g)P||_HS^2 <= |G|*(1+9/b^4)*sourceDim^2.

**Bounds.** The numerical second-moment error is explicit; producing the coefficient and moment certificates remains an analytic/automorphic extraction problem.

## R16: `targetDim_le_card_mul_besselDegree_mul_mass`

Source: [grh/Lean/grh/src/New/Spanning/SecondMoment/SpanningTheorem.lean:93](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Spanning/SecondMoment/SpanningTheorem.lean#L93). Class **(iii)**.

```lean
theorem targetDim_le_card_mul_besselDegree_mul_mass :
    D.targetDim ≤ Nat.card D.chosenGL * D.filling.besselDegree * mass D.E D.r := by
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** A coded target basis and dimension bound v<=|G|*degree*mass; its product with the moment bound cancels degree*mass.

**Bounds.** The source uses equality of multiplicities between indefinite and definite spaces and a mass formula; finite basis enumeration and exact rank certification are absent here.

## R17: `hasAmplitudeBlocks_scaledPoincare`

Source: [grh/Lean/grh/src/New/Spanning/SecondMoment/SpanningTheorem.lean:168](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Spanning/SecondMoment/SpanningTheorem.lean#L168). Class **(iii)**.

```lean
theorem hasAmplitudeBlocks_scaledPoincare :
    D.filling.HasAmplitudeBlocks D.levelRepresentation D.scaledPoincare := by
```

Principal dependencies: R21, R45.

**Finite consequence.** For the finite selected group elements and source coordinates, a certified approximation to P^*rho(g)P equals a finite truncation of the amplitude sum within an explicitly budgeted error.

**Bounds.** The reference gives an exact infinite-sum/integral identity; a primitive-recursive truncation schedule and error transport are required.

**Qualification.** An explicit final moment bound does not by itself supply a computable modulus for this identity.

## R18: `bad_types_rare`

Source: [grh/Lean/grh/src/New/Spanning/SecondMoment/SpanningTheorem.lean:244](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Spanning/SecondMoment/SpanningTheorem.lean#L244). Class **(i)**.

```lean
theorem bad_types_rare :
    (∀ i : Fin 2, IsCentralProj (D.goodIdempotentAbove i)) ∧
    D.levelRepresentation.asAlgebraHom (piTensorElem D.goodIdempotentAbove) =
      (D.principalRep (D.spaceY 0)).asAlgebraHom D.e₀ ∧
    ∀ i : Fin 2, ((1 - D.goodIdempotentAbove i).coeff 1).re ≤ (D.b ^ 8)⁻¹ / 2 :=
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** Finite group-algebra matrices e_0,e_1 are central idempotents, their tensor gives the chosen projector, and Re((1-e_i)[1])<=b^-8/2.

**Bounds.** Finite group/character tables and degree/count inequalities are bounded once fields and character values are explicitly coded.

**Qualification.** An algebraic-field code for character values is necessary; no infinite Galois representation is needed for this finite group calculation.

## R19: `sum_hilbertSchmidtNorm_scaledPoincare_sq_le`

Source: [grh/Lean/grh/src/New/Spanning/SecondMoment/SpanningTheorem.lean:270](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Spanning/SecondMoment/SpanningTheorem.lean#L270). Class **(iii)**.

```lean
theorem sum_hilbertSchmidtNorm_scaledPoincare_sq_le [Fintype D.chosenGL] :
    ∑ s : D.chosenGL,
        hilbertSchmidtNorm (D.scaledPoincare.adjoint ∘ₗ D.principalRep (D.spaceY 0) s ∘ₗ
          D.scaledPoincare) ^ 2 ≤
      (1 + 9 / D.b ^ 4) * D.filling.mainSecondMoment := by
```

Principal dependencies: R17, R46.

**Finite consequence.** The finite moment sum has upper bound (1+9/b^4)*mainSecondMoment.

**Bounds.** Explicit final error; amplitude sums still arise from infinite analytic objects.

## R20: `HasAmplitudeBlocks.isNearIsometry_piTensorElem_comp`

Source: [grh/Lean/grh/src/New/Spanning/Unfolding/Moments.lean:1187](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Spanning/Unfolding/Moments.lean#L1187). Class **(iii)**.

```lean
theorem HasAmplitudeBlocks.isNearIsometry_piTensorElem_comp [WeilData E]
    (hP : S.HasAmplitudeBlocks ρ P)
    (hρ : ∀ (s : S.ResidueGL) (x y : V), ⟪ρ s x, ρ s y⟫_ℂ = ⟪x, y⟫_ℂ)
    (hg : ∀ i : Fin 2, IsCentralProj (g i))
    (hg_small : ∀ i : Fin 2, ((1 - g i).coeff 1).re ≤ (S.b ^ 8)⁻¹ / 2) :
    IsNearIsometry (ρ.asAlgebraHom (piTensorElem g) ∘ₗ P) (5 * (S.b ^ 4)⁻¹) := by
```

Principal dependencies: R17, R18.

**Finite consequence.** From finite amplitude certificates, certify ||P^*P-I||_HS^2 and bad-projector mass, then deduce a lower Gram bound with error5*b^-4.

**Bounds.** Final constants are explicit; finite matrices and residual bounds for the amplitude input are required.

## R21: `poincare_eq_poincareMap_comp`

Source: [grh/Lean/grh/src/New/Spanning/Unfolding/SeriesPeriod.lean:749](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Spanning/Unfolding/SeriesPeriod.lean#L749). Class **(iii)**.

```lean
theorem poincare_eq_poincareMap_comp :
    D.poincare = D.filling_fits.poincareMap ∘ₗ D.sourceFormCoords.toLinearMap :=
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** An exact finite normalization or a controlled approximation identifies the source-coordinate map used in spread with the map used in the seesaw identity.

**Bounds.** Definitions besselPoint and besselForm use chosen witnesses of an existence theorem. No bounded algebraic presentation of the common normalization is supplied.

## R22: `span_isShort_ramifiedSourceForms_eq_top`

Source: [grh/Lean/grh/src/New/UpperBound/Size/ShortColumns.lean:1002](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/UpperBound/Size/ShortColumns.lean#L1002). Class **(iii)**.

```lean
lemma span_isShort_ramifiedSourceForms_eq_top {P : Parameters} (D : Data P) :
    span ℂ {φ : D.ramifiedSourceForms | IsShort D.errorUnit.exp (φ : D.SourceForm).val} = ⊤ := by
```

Principal dependencies: R28.

**Finite consequence.** A finite coded source basis whose ramifying images span the ramified source, with integral coefficients and squared conjugate norms <=exp(errorUnit).

**Bounds.** There are explicit short-basis and class-count bounds; extraction of bounded lists of classes/coordinates and all required exact field certificates remains necessary.

## R23: `seesaw_identity`

Source: [grh/Lean/grh/src/New/UpperBound/Seesaw/SeesawIdentity.lean:624](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/UpperBound/Seesaw/SeesawIdentity.lean#L624). Class **(iii)**.

```lean
theorem seesaw_identity {P : Parameters} {D : Data P}
    (t : (WeylIndex (D.X 0) D.columnCount → ℂ) →ₗ[ℂ] ℂ) (g : GInf D.E (D.signsY 0)) :
    ∃ c : ℂˣ, ∀ ϑ : D.Twist, ∃ Ψ : D.Translations →₀ ℂ, IsChainDatum ϑ Ψ ∧
      ∀ φ : D.ramifiedSourceForms,
        lowerChain ϑ (D.poincareAt g t φ) = (c : ℂ) • compositeLift ϑ Ψ φ := by
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** For each needed finite twist and selected source column, one common nonzero normalization c identifies the lower lift with a coded admissible finite upper-chain combination.

**Bounds.** The source gives finitely supported chain data and explicit combination-size bounds, but obtains the equality from adelic integrals/unfolding and arbitrary complex normalizations.

**Qualification.** A finite matrix identity may replace it; defining such matrices and proving this identity is an open input, not an already extracted theorem.

## R24: `weylNormSq_compositeLift_le`

Source: [grh/Lean/grh/src/New/UpperBound/Size/ArchimedeanSize.lean:436](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/UpperBound/Size/ArchimedeanSize.lean#L436). Class **(iii)**.

```lean
theorem weylNormSq_compositeLift_le {P : Parameters} {D : Data P}
    {Ψ : D.Translations →₀ ℂ} (hΨ : D.IsChainDatum 1 Ψ) {σ : ℂ ≃+* ℂ} {φ : D.SourceForm} {B : ℝ}
    (hB : ∀ g : Gf D.E (D.X 0), weylNormSq (σ ∘ (φ : D.FormX 0).val g) ≤ exp B)
    (y : Gf D.E (D.Y D.m)) :
    weylNormSq (σ ∘ (compositeLift TameChar.one Ψ φ).val y) ≤
      exp (B + (D.mainAmount - D.m * D.totalRemainder +
        2 * ∑ p ∈ D.smallNonsplitPrimes, D.gain p * log p + D.errorUnit)) := by
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** At selected columns, a rational norm upper certificate has exponent B+H-m*rem+2*sum gain_p log p+errorUnit.

**Bounds.** All final exponents are explicit; jet coefficients/period normalizations and algebraicity need bounded codes and analytic error budgets.

## R25: `normSqAt_goodProjTranslate_le`

Source: [grh/Lean/grh/src/New/UpperBound/Size/ArchimedeanSize.lean:526](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/UpperBound/Size/ArchimedeanSize.lean#L526). Class **(ii)**.

```lean
lemma normSqAt_goodProjTranslate_le {P : Parameters} {D : Data P} {σ : ℂ ≃+* ℂ}
    {z : ↥(D.principalForms (D.spaceY 0))} {s : D.chosenGL} {B : ℝ}
    (hB : ∀ g : Gf D.E (D.Y D.m), weylNormSq (σ ∘ (D.lowerChain TameChar.one z).val g) ≤ exp B) :
    (D.lowerChainAtLevel TameChar.one (D.goodProjTranslate s z).val).normSqAt σ ≤
      exp (D.x ^ 99 + B) := by
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** Finite good projection increases the logarithmic squared norm by at most x^99.

**Bounds.** Uses finite group order and class-count upper bounds; once finite coefficient/conjugate data are supplied, elementary rational log intervals suffice.

**Qualification.** The finite sum estimate itself has explicit loss; this is separate from constructing the source forms.

## R26: `exists_colengthDvd_gaugeLe_compositeLift`

Source: [grh/Lean/grh/src/New/UpperBound/Divisibility/LocalDivisibility.lean:393](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/UpperBound/Divisibility/LocalDivisibility.lean#L393). Class **(iii)**.

```lean
theorem exists_colengthDvd_gaugeLe_compositeLift {P : Parameters} {D : Data P} {p : ℕ}
    [hp : Fact p.Prime] [PadicPlace p] :
    ∃ (l : ℕ) (S : Submodule embValRing D.SourceForm),
      l ≤ D.allowedLoss p / 2 * finrank ℂ D.SourceForm ∧
      ColengthDvd D.integralSourceForms S (p ^ l) ∧
      ∀ (ϑ : D.Twist) (Ψ : D.Translations →₀ ℂ), IsChainDatum ϑ Ψ → p.Coprime ϑ.normQ →
        ∀ φ ∈ S, φ ∈ D.ramifiedSourceForms →
          GaugeLe 1 (p ^ (D.allowedLoss p - D.gain p)) (compositeLift ϑ Ψ φ) := by
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** For each relevant prime p, explicit integral carrying matrices have determinant valuation j<=allowedLoss_p*sourceDim/2 and make selected lifted columns divisible by gain_p-allowedLoss_p.

**Bounds.** Four cases (split/large, nonsplit nonexceptional, exceptional, and p=N) are explicit. CM/local-field coefficient realization and bounded carrying matrices remain necessary.

**Qualification.** Large/split primes have zero gain/loss; a finite support proof is available for gain, not automatically for the final global height multiplier.

## R27: `indexLe_of_mem_image_projectedPoincare`

Source: [grh/Lean/grh/src/New/Reduction/ShortAndEnough.lean:263](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/ShortAndEnough.lean#L263). Class **(iii)**.

```lean
lemma indexLe_of_mem_image_projectedPoincare (s : D.chosenGL) {n : ℕ} {y : Fin n → D.targetForms}
    (hy : ∀ i : Fin n, y i ∈ D.projectedPoincare s '' D.integralRamified) :
    D.targetLattice.IndexLe y (finrank ℂ D.ramifiedSourceForms * D.errorUnit) D.gainExponent := by
```

Principal dependencies: R26, R28, R29, R41, R43.

**Finite consequence.** One selected translate costs at most sourceRank*errorUnit in the finite prime-sum index certificate.

**Bounds.** The factor-two comparison of source and ramified-source dimensions is explicit; local witnesses are not uniformly bounded here.

## R28: `finrank_sourceForm_le_two_mul`

Source: [grh/Lean/grh/src/New/Reduction/ShortAndEnough.lean:217](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/ShortAndEnough.lean#L217). Class **(i)**.

```lean
lemma finrank_sourceForm_le_two_mul :
    finrank ℂ D.SourceForm ≤ 2 * finrank ℂ D.ramifiedSourceForms := by
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** Given coded ramifying operators and their nullity bounds, sourceDim<=2*ramifiedSourceDim.

**Bounds.** Finite rank-nullity and the explicit guard f/(N-1)<=1/2.

**Qualification.** Requires exact finite matrix presentation, not real numerical rank estimation.

## R29: `projectedPoincare_mem_integralVectors`

Source: [grh/Lean/grh/src/New/Reduction/ShortAndEnough.lean:231](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/ShortAndEnough.lean#L231). Class **(iii)**.

```lean
lemma projectedPoincare_mem_integralVectors {ι : PrimePadicIso} (s : D.chosenGL)
    {φ : D.ramifiedSourceForms}
    (hφ : ∀ (ϑ : D.Twist) (Ψ : D.Translations →₀ ℂ), IsChainDatum ϑ Ψ →
      Nat.Coprime ι.1 ϑ.normQ → letI := ι.place
```

Principal dependencies: R23.

**Finite consequence.** For each selected local prime/twist certificate, the scaled projected source columns satisfy the target integrality congruences.

**Bounds.** Seesaw equality and floor of gain-loss provide the formal implication; no new uniform bound on the input local witnesses.

## R30: `covolume_add_index_nonneg`

Source: [grh/Lean/grh/src/New/Reduction/Lattices/TwistedLattice.lean:490](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/Lattices/TwistedLattice.lean#L490). Class **(iii)**.

```lean
theorem covolume_add_index_nonneg {n n' : ℕ} {y : Fin n → V} {z : Fin n' → V}
    (h_inj : ∀ ξ : T, Function.Injective (L.lift ξ))
    (h_indep : LinearIndependent ℂ (Sum.elim y z)) (h_card : finrank ℂ V = n + n')
    {θ : PrimePadicIso → T} (hθ : ∀ ι : PrimePadicIso, L.IsAllowed ι.prime (θ ι))
    {c δ b_volume b_short b_denom g : ℝ} (hc : L.CovolumeLe y c)
    {k : ℕ → ℤ} (hδ : L.IndexLe y δ k)
    (hg : ∀ᶠ M : ℕ in atTop, g ≤ ∑ p ∈ range M with p.Prime, (k p : ℝ) * log p)
    {γ : T → ℂ} (hγ_ne : ∀ ξ : T, γ ξ ≠ 0)
    (hz_int : ∀ (i : Fin n') (ι : PrimePadicIso) (ξ : T), L.IsAllowed ι.prime ξ →
      γ ξ • L.lift ξ (z i) ∈ L.lattice ξ ι)
    (hz_short : ∀ (i : Fin n') (σ : ℂ ≃+* ℂ), L.normSqAt (z i) σ ≤ exp b_short)
    (hγ : HeightLe b_denom fun ι : PrimePadicIso ↦ ((‖γ (θ ι)‖ : ℂ) ^ 2)⁻¹)
    (hZ : HeightLe b_volume fun ι : PrimePadicIso ↦ L.volume 1 / L.volume (θ ι)) :
    0 ≤ c + (2 * δ - 2 * n * g) + n' * (b_short + b_denom) + b_volume := by
```

Principal dependencies: R05, R37.

**Finite consequence.** For a common nonzero coded full Gram determinant, its upper archimedean bound plus twice local index loss minus twice gained divisibility plus completion and ratio-height costs is nonnegative.

**Bounds.** Finite determinant identities are explicit; the height input still quantifies over all prime-adic embeddings and arbitrary complex multipliers.

## R31: `exists_span_isAuxiliaryForm_eq_top`

Source: [grh/Lean/grh/src/New/Determinant/Twist/LongForms.lean:56](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Determinant/Twist/LongForms.lean#L56). Class **(iii)**.

```lean
theorem exists_span_isAuxiliaryForm_eq_top :
    ∃ γ : D.MFoldTwist → ℂ, (∀ ϑ, γ ϑ ≠ 0) ∧ γ 1 = 1 ∧
      (∀ {θ : PrimePadicIso → D.MFoldTwist}, D.HasSmallRatios θ →
        HeightLe D.b fun ι ↦ ((‖γ (θ ι)‖ : ℂ) ^ 2)⁻¹) ∧
      span ℂ {y : D.targetForms | D.IsAuxiliaryForm γ y} = ⊤ := by
```

Principal dependencies: R38.

**Finite consequence.** Supply at most v auxiliary columns completing the selected family, with squared-norm cost2*x1^2*b^2 and denominator-height cost b per completed column.

**Bounds.** The source bounds costs, but gives an unbounded spanning set and a normalization function over all twists.

## R32: `New.exists_isRegularFamily`

Source: [grh/Lean/grh/src/New/Congruences/FitTwistsExist.lean:517](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/FitTwistsExist.lean#L517). Class **(iii)**.

```lean
lemma New.exists_isRegularFamily {P : Parameters} (D : Data P) :
    ∃ θ : PrimePadicIso → D.MFoldTwist, D.IsRegularFamily θ := by
```

Principal dependencies: R40.

**Finite consequence.** For a finite relevant-prime list and its algebraic embeddings, provide one coded twist per local condition and bounded determinant-denominator certificates.

**Bounds.** The source uses choice over PrimePadicIso and Selmer/Galois twist existence; no primitive-recursive modulus/conductor bound is given here.

**Qualification.** A finite list of twists suffices only after relevant-prime and coefficient-field bounds are justified.

## R33: `heightLe_liftDeterminant_ratio`

Source: [grh/Lean/grh/src/New/OneLift/LiftVolumeHeight.lean:603](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/OneLift/LiftVolumeHeight.lean#L603). Class **(iii)**.

```lean
lemma heightLe_liftDeterminant_ratio {θ : PrimePadicIso → D.MFoldTwist} (hθ : D.IsRegularFamily θ)
    (j : D.LiftIndex) :
    HeightLe (D.targetDim * (D.k * (D.logB * D.denominatorBudget - D.directionAmount)))
      fun ι : PrimePadicIso ↦ D.liftDeterminant 1 j / D.liftDeterminant (θ ι) j := by
```

Principal dependencies: R39, R32.

**Finite consequence.** For each lift j<=m and each relevant prime, a finite determinant ratio has a certified logarithmic height <=v*k*(logB*denominatorBudget-directionAmount).

**Bounds.** Uses comparison operators and denominator bounds; the nonzero determinant numerator, coefficient field and all prime supports need effective codes.

## R34: `heightLe_chainDeterminant_one_div`

Source: [grh/Lean/grh/src/New/Determinant/Twist/LongForms.lean:110](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Determinant/Twist/LongForms.lean#L110). Class **(iii)**.

```lean
lemma heightLe_chainDeterminant_one_div {θ : PrimePadicIso → D.MFoldTwist} (hθ : D.HasSmallRatios θ)
    (h_single : ∀ j ∈ Icc 1 D.m,
      HeightLe (D.targetDim * (D.f * D.a * D.logB ^ 4 / D.m - D.k * D.directionAmount))
        fun ι : PrimePadicIso ↦ D.liftDeterminant 1 j / D.liftDeterminant (θ ι) j) :
    HeightLe (D.targetDim * (D.b + D.f * D.a * D.logB ^ 4 - D.mainAmount))
      fun ι : PrimePadicIso ↦ D.chainDeterminant (1 : D.MFoldTwist) / D.chainDeterminant (θ ι) := by
```

Principal dependencies: R33, R35.

**Finite consequence.** Multiply the m finite determinant-ratio certificates plus their common scalar certificate to obtain height <=v*(b+L-H).

**Bounds.** The finite multiplication step is explicit; the source height witnesses remain arbitrary complex numbers/functions.

## R35: `exists_chainDeterminant_eq_norm_pow_mul_prod`

Source: [grh/Lean/grh/src/New/Determinant/Chain/NormOfChain.lean:236](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Determinant/Chain/NormOfChain.lean#L236). Class **(iii)**.

```lean
theorem exists_chainDeterminant_eq_norm_pow_mul_prod :
    ∃ c : D.MFoldTwist → ℂ,
      (∀ {θ : PrimePadicIso → D.MFoldTwist}, D.HasSmallRatios θ →
        HeightLe D.b fun ι ↦ (‖c 1 / c (θ ι)‖ : ℂ)) ∧
      ∀ ϑ, D.chainDeterminant ϑ =
        (‖c ϑ‖ : ℂ) ^ D.targetDim * ∏ j ∈ Icc 1 D.m, D.liftDeterminant ϑ j := by
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** At finitely many used twists, exact determinant-factorization identities relate the chain determinant to the product of the single-lift determinants and a bounded common scalar.

**Bounds.** The reference supplies a height bound for the scalar but not an explicit algebraic coefficient presentation or primitive-recursive degree/height bound.

## R36: `log_product_formula`

Source: [grh/Lean/grh/src/New/Reduction/Lattices/Heights.lean:50](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/Lattices/Heights.lean#L50). Class **(ii)**.

```lean
lemma log_product_formula {M : ℕ} {q : ℚ} (h_num_lt : q.num.natAbs < M) (h_den_lt : q.den < M) :
    log q + ∑ p ∈ range M with p.Prime, log (padicNorm p q) = 0 := by
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** For nonzero a/b in Q and M>max(|a|,b), the finite prime valuation sum cancels log|a/b|.

**Bounds.** Fully finite factorization with explicit prime cutoff; logarithms admit explicit rational intervals. Can instead use the equivalent exact multiplicative identity.

## R37: `nonneg_of_one`

Source: [grh/Lean/grh/src/New/Reduction/Lattices/Heights.lean:180](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/Lattices/Heights.lean#L180). Class **(iii)**.

```lean
lemma nonneg_of_one (h_one : HeightLe c 1) : 0 ≤ c := by
```

Principal dependencies: R36, R47.

**Finite consequence.** For an explicitly presented nonzero algebraic multiplier, finite conjugate norm bounds and a complete finite prime-factor/valuation certificate imply nonnegative total logarithmic budget.

**Bounds.** The source first proves an unspecified complex H algebraic from bounds under every C~Qpbar isomorphism, then chooses M=N0+|Norm(H).num|+Norm(H).den+1. Neither degree nor norm cutoff is bounded by the selected input.

## R38: `exists_span_short_lifts_eq_top`

Source: [grh/Lean/grh/src/New/Determinant/AuxiliaryForms/SpanningForms.lean:773](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Determinant/AuxiliaryForms/SpanningForms.lean#L773). Class **(iii)**.

```lean
lemma exists_span_short_lifts_eq_top : ∃ c : D.MFoldTwist → ℂˣ,
    D.HasAbsUpToNormPower (fun ϑ : D.MFoldTwist ↦ c ϑ)
      (∏ i ∈ range D.m, ∏ j ∈ range D.m, D.turnRatio i j) ∧
    span ℂ {y : D.principalForms (D.spaceY 0) |
      (∀ (ϑ : D.MFoldTwist) (l : ℕ) [Fact l.Prime] (place : PadicPlace l), l.Coprime ϑ.normQ →
        (c ϑ / c 1 : ℂ) • D.lowerChainAtLevel ϑ y ∈ integralForms (l := l) place) ∧
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** A finite list of auxiliary target generators and finitely many twist-normalization values have certified integrality and short-norm bounds.

**Bounds.** The source provides numerical norm/denominator costs but uses adelic forms, periods and chosen normalizations; a finite list with exact coefficient bounds is not supplied.

## R39: `isComparisonOperator_comparisonOp`

Source: [grh/Lean/grh/src/New/OneLift/LiftVolumeHeight.lean:428](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/OneLift/LiftVolumeHeight.lean#L428). Class **(iii)**.

```lean
theorem isComparisonOperator_comparisonOp (j : D.LiftIndex) :
    IsComparisonOperator j (comparisonOp j) where
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** At the selected lifts and twists, finite comparison matrices satisfy the same pairing identity, false-lift annihilation, local integrality, and norm bound.

**Bounds.** The source bounds operator norms but constructs the operator through analytic/theta objects and orthogonal projection; exact coded entries and rank separation are required.

## R40: `New.Selmer.exists_mFoldTwist_hasDenominatorsLe`

Source: [grh/Lean/grh/src/New/Congruences/FitTwistsExist.lean:475](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/FitTwistsExist.lean#L475). Class **(iii)**.

```lean
lemma New.Selmer.exists_mFoldTwist_hasDenominatorsLe {P : Parameters} (D : Data P) {ℓ : ℕ}
    [ThePrime ℓ] (ι : PadicIso ℓ) :
    ∃ τ : D.MFoldTwist, ℓ.Coprime τ.normQ ∧
      (∀ (j : D.LiftIndex) (p : D.CriticalPair) (s : ℤˣ), p.IsRamified →
        ‖ι.ιℓ (p.ratio (τ.powTwist j) s)⁻¹‖ ≤ exp (twistError ℓ D * log ℓ)) ∧
      ∀ j : D.LiftIndex, D.HasDenominatorsLe ι.ιℓ (τ.powTwist j) j (clearingBound D ℓ * log ℓ +
        padicValNat ℓ (Nat.card (StdClasses (n := Unit) D.chosenLevel)) * log ℓ) := by
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** For finitely many eigensystems/lifts at one prime, one coded twist satisfies all denominator and local ratio constraints simultaneously.

**Bounds.** Finite number of eigensystems is established abstractly; no explicit enumeration bounds, bounded finite quotient for Galois data, or effective auxiliary prime search is supplied.

## R41: `indexLe_of_colengthDvd`

Source: [grh/Lean/grh/src/New/Reduction/Lattices/TwistedLattice.lean:206](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/Lattices/TwistedLattice.lean#L206). Class **(i)**.

```lean
lemma indexLe_of_colengthDvd {n : ℕ} {y : Fin n → V} {δ : ℝ} {e : ℕ → ℝ}
    (he_nonneg : ∀ l : ℕ, 0 ≤ e l)
    (he_sum : ∀ U : Finset ℕ, (∀ l ∈ U, l.Prime) → ∑ l ∈ U, e l * log l ≤ δ)
    (h_local : ∀ ι : PrimePadicIso, ∃ (j : ℕ) (M : Submodule ι.integers V),
      j ≤ e ι.prime ∧ (∀ i : Fin n, y i ∈ M) ∧ ColengthDvd M (L.scaledIntegralVectors ι (k ι.prime)) ((ι.prime : ℕ) ^ j)) :
    L.IndexLe y δ k := by
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** Finite carrying matrices with determinant divisibility imply the corresponding finite signed logarithmic index inequalities.

**Bounds.** Finite minors and determinant expansion suffice for supplied coefficient/local data.

**Qualification.** Its full source statement uses all prime-adic embeddings; class i refers only to the bounded matrix-certificate inference and does not manufacture those embeddings or witnesses.

## R42: `exists_extend_basis_of_span_eq_top`

Source: [grh/Lean/grh/src/Lib/General/LinearAlgebra/GramDeterminant.lean:34](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/Lib/General/LinearAlgebra/GramDeterminant.lean#L34). Class **(i)**.

```lean
lemma exists_extend_basis_of_span_eq_top {n : ℕ} {S : Set V} {y : Fin n → V}
    (hy : LinearIndependent ℂ y) (hS : span ℂ S = ⊤) :
    ∃ (n' : ℕ) (z : Fin n' → V),
      (∀ i : Fin n', z i ∈ S) ∧
      LinearIndependent ℂ (Sum.elim y z) ∧
      finrank ℂ V = n + n' := by
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** Complete the selected independent columns with columns from the supplied finite auxiliary spanning list.

**Bounds.** At most v-r columns; bounded search among the supplied list with exact rank certificates.

**Qualification.** This completes an already chosen independent family; R06 instead selects an independent subfamily from the translated short family.

## R43: `sum_allowedLoss_mul_log_le`

Source: [grh/Lean/grh/src/New/UpperBound/Size/Estimates.lean:397](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/UpperBound/Size/Estimates.lean#L397). Class **(ii)**.

```lean
lemma sum_allowedLoss_mul_log_le (U : Finset ℕ) :
    ∑ p ∈ U, D.allowedLoss p * Real.log p ≤ D.errorUnit := by
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** For a finite list of primes, sum allowedLoss_p*log p<=errorUnit.

**Bounds.** The summands and numerical budget are explicit; finite logarithm and prime-sum estimates must be recoded, with no limit object required for the displayed finite consequence.

## R44: `sum_log_smallNonsplitPrimes_union_le`

Source: [grh/Lean/grh/src/New/Reduction/ShortAndEnough.lean:83](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/ShortAndEnough.lean#L83). Class **(ii)**.

```lean
lemma sum_log_smallNonsplitPrimes_union_le : ∑ l ∈ D.smallNonsplitPrimes ∪ {D.N}, log l ≤ D.b := by
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** Sum of log p over p<x1 nonsplit or p=N is <=b.

**Bounds.** Finite set, elementary estimate ceil(x1)*x1+log N<=b; explicit rational log intervals suffice.

## R45: `petersson_poincare`

Source: [grh/Lean/grh/src/New/Spanning/Unfolding/PoincareSeries.lean:715](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Spanning/Unfolding/PoincareSeries.lean#L715). Class **(iii)**.

```lean
theorem petersson_poincare {S : Filling E 𝔰} {V : Space E 𝔰.BesselIndex ε}
    {l : NumberField.InfinitePlace E → HCParam ε} {kw : NumberField.InfinitePlace E → ℕ → ℕ}
    {Y : Grading V S.N 𝔰.κ (2 * 𝔰.ϱ + 1)} {η : Gf E 𝔰.κ} {X : S.Fits V l kw Y η} [S.IsAdmissible]
    (c c' : S.Classes) (i i' : S.BesselCoord) {k : stdLevel E 𝔰.BesselIndex} {s : S.ResidueGL}
    (hs : stdLevel.reduceFamily (fun w : Σ j : Fin 2, S.chosenPlaces j ↦ (w.snd : FinPlace E)) k =
      Sigma.uncurry s) :
    inner ℂ
        (V.formRep (typeKernel l ε) (k : Gf E 𝔰.BesselIndex)
          (X.poincareMap (EuclideanSpace.single (c', i') 1) : V.Form (typeKernel l ε)))
        (X.poincareMap (EuclideanSpace.single (c, i) 1)) =
      volume.real S.stdPrincipalLevel.carrier *
        S.amplitudeSum .full Set.univ c s c' (i, i') := by
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** At the finite selected coordinate pairs, replace the Petersson product by a finite amplitude sum with a certified rational error.

**Bounds.** Exact integral/infinite-series unfolding is proved; the entrywise approximation modulus needed by PRA is not part of this theorem.

## R46: `sum_secondMoment_le`

Source: [grh/Lean/grh/src/New/Spanning/Unfolding/MomentBounds.lean:441](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Spanning/Unfolding/MomentBounds.lean#L441). Class **(iii)**.

```lean
theorem sum_secondMoment_le [S.IsAdmissible] {V : Type*} [NormedAddCommGroup V]
    [InnerProductSpace ℂ V] [WeilData E] (u : S.ResidueGL → V)
    (h_posType : ∀ a b : S.ResidueGL,
      ⟪u a, u b⟫_ℂ = (secondMoment (S.amplitudeSum .full Set.univ) {a⁻¹ * b} :
      ℝ))
    (h_one : secondMoment (S.amplitudeSum .full Set.univ) {1} ≤ 2 * S.sourceDim) :
    ∑ s : S.ResidueGL, secondMoment (S.amplitudeSum .full Set.univ) {s} ≤
      (1 + 9 / S.b ^ 4) * S.mainSecondMoment := by
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** A finite positive-type kernel on the chosen finite group, with certified block estimates, satisfies total second moment <=(1+9/b^4)*mainSecondMoment.

**Bounds.** The finite maximization step can be bounded; the amplitude kernel entries come from infinite sums and require quantitative finite replacement.

**Qualification.** Finite.exists_max itself is not an essential non-effective obstruction once exact coded comparison data are given.

## R47: `New.isAlgebraic_of_norm_complexToCp_le`

Source: [grh/Lean/grh/src/Lib/General/NumberTheory/PadicLimitsValuation.lean:50](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/Lib/General/NumberTheory/PadicLimitsValuation.lean#L50). Class **(iii)**.

```lean
lemma New.isAlgebraic_of_norm_complexToCp_le {ℓ : ℕ} [Fact ℓ.Prime] {x : ℂ} {c : ℝ}
    (h_bound : ∀ ι : ℂ ≃+* PadicAlgCl ℓ, ‖complexToCp (p := ℓ) ι x‖ ≤ c) : IsAlgebraic ℚ x := by
```

Principal dependencies: finite/local inputs described below.

**Finite consequence.** Avoid this global theorem by supplying a defining polynomial, a nonzero algebraic coordinate, its finite conjugate list and degree/height bounds for every multiplier used.

**Bounds.** The theorem only proves algebraicity from all isomorphisms; it supplies no polynomial, degree, or coefficient-height bound.

**Qualification.** This is a concrete obstruction to mechanically extracting a bounded product-formula certificate; it is not a proof of unprovability in PRA.

