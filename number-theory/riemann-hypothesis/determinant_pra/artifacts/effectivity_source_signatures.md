# Effectivity boundary: exact source signatures

Commit `161683ec208cf08df64e35d3e159e0d74dd7407f`.

## E01: _root_.New.Grading.exists_integral_eq_sum_over_cut

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/UpperBound/Seesaw/IntegralAsCosetSum.lean#L367); line 367; class (iii); supplementary: False.

```lean
lemma _root_.New.Grading.exists_integral_eq_sum_over_cut (A : Subgroup (Gf E ι)) [hA : IsLevel A]
    (a : GInf E ε → ℂ) :
    ∃ κ : ℂ, ∀ {J : Subgroup (Gf E ι)} [IsLevel J] {T : Finset (Gf E ι ⧸ J)} {f : G E ε → ℂ}
      (b : Gf E ι ⧸ J → ℂ) (_hf_cont : Continuous f) (_hf_rat : Y.ratBessel.FixesLeft f)
      (_hf_int : Integrable f Y.ratBessel.quotMeasure)
      (_hT_stable : ∀ p : Y.besselFin, ↑p ∈ A → ∀ t : Gf E ι ⧸ J, t ∈ T ↔ p • t ∈ T)
      (_hf_supp : ∀ g : G E ε, f g ≠ 0 → coverMultiplicity Y.besselFin A T g.2 ≠ 0)
      (_h_period : ∀ t : G E ε, ↑t.2 ∈ T → ∫ r : Y.besselGroup, f (r * t) ∂Y.besselMeasure =
        stdLevelIndex J * (a t.1 * b t.2)),
      ∫ g : G E ε, f g ∂Y.ratBessel.quotMeasure =
        κ * ∑ t ∈ T, (coverMultiplicity Y.besselFin A T t : ℂ)⁻¹ * b t := by
```

**Finite consequence:** Equality of explicitly bounded finite coset sums, with marked normalization scalar.

**Remaining obligation:** Proof chooses a measurable cutoff for a proper action and defines a scalar by an integral; no rational rate or scalar field/height packet is returned.

## E02: seesaw_identity

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/UpperBound/Seesaw/SeesawIdentity.lean#L624); line 624; class (iii); supplementary: False.

```lean
theorem seesaw_identity {P : Parameters} {D : Data P}
    (t : (WeylIndex (D.X 0) D.columnCount → ℂ) →ₗ[ℂ] ℂ) (g : GInf D.E (D.signsY 0)) :
    ∃ c : ℂˣ, ∀ ϑ : D.Twist, ∃ Ψ : D.Translations →₀ ℂ, IsChainDatum ϑ Ψ ∧
      ∀ φ : D.ramifiedSourceForms,
        lowerChain ϑ (D.poincareAt g t φ) = (c : ℂ) • compositeLift ϑ Ψ φ := by
```

**Finite consequence:** For each needed twist and each selected source column, a finite exact matrix identity lower = c times upper, with support, integrality and size certificates.

**Remaining obligation:** A complex unit c and finitely supported coefficient family are selected; source does not bound algebraic degrees/heights of a packet realizing the entries.

## E03: exists_scaled_formalParam

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/Lib/CM/FormalGroup/FormalParameter.lean#L224); line 224; class (iii); supplementary: False.

```lean
lemma exists_scaled_formalParam : ∃ (ϖ : ℂ_[p]) (Y : (valRingCp p)⟦X⟧),
    ‖ϖ‖ = (p : ℝ) ^ (-varpiValuation d p) ∧
    rescale ϖ C.formalParam = ϖ • seriesToCp Y ∧
    PowerSeries.C (piPrimeInt d) ∣ Y - Y ^ primeNorm d p - X ∧
    ∀ n : ℕ, piPrimeInt d ∣ coeff n Y - if ∃ j : ℕ, n = primeNorm d p ^ j then 1 else 0 := by
```

**Finite consequence:** Truncated polynomial congruences Y-Y^q=X mod pi through degree J, together with the marked source-parameter substitution.

**Remaining obligation:** Uses a completed algebraically closed field and a whole power series. A bound for the common coefficient field and a source-identification proof are needed.

## E04: exists_negLogTheta_frobenius_congruence

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Derivatives/FormalGroup/FrobeniusCongruence.lean#L257); line 257; class (iii); supplementary: False.

```lean
lemma exists_negLogTheta_frobenius_congruence (hp : chiK d p ≠ 1) :
    ∃ H : ℂ_[p]⟦X⟧, H ∈ C.integralSeriesRing ∧
      (primeNorm d p : ℂ_[p]) • C.negLogTheta - rescale (ιₚ (piPrime d p)) C.negLogTheta =
        ιₚ (piPrime d p) • H := by
```

**Finite consequence:** Coefficient equations q*g_n-pi^n*g_n=pi*H_n for n<J after denominators are cleared in a finite residue ring.

**Remaining obligation:** Membership in the integral series ring and the relation to the original CM theta jet are not merely ring-table axioms.

## E05: exists_hasNormalForm_jetSeries

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Derivatives/Vacuum/Divisibility.lean#L201); line 201; class (iii); supplementary: False.

```lean
theorem exists_hasNormalForm_jetSeries [Fintype n] [DecidableEq n] {ε : n → ℤˣ}
    {V : Space (E P s) n ε} [V.IsStd] [PadicPlace p] (hp_nonsplit : chiK P.d p ≠ 1) {f : 𝒮 V}
    (hf : f ∈ standardData V 1) {c : ℂ} (hc : ‖ιₚ c‖ ≤ 1) :
    ∃ (ϖ : ℂ_[p]) (l : ℕ → ℕ → valRingCp p), ‖ϖ‖ = p ^ (-varpiValuation P.d p) ∧
      HasNormalForm (partnerExponents P.d p) (P.partner s p) ϖ l
        ((V.jetSeries (c * P.jetScale s) f).map ιₚ) := by
```

**Finite consequence:** Finite normal-form coefficient identity at degree <J; only (e,j) with (p^e+1)*p^j<J enter.

**Remaining obligation:** The witnesses varpi,l,W live over O_Cp. A marked finite coefficient packet for the actual source jet remains necessary.

## E06: norm_jet_minorProd_jetSeries_le

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Derivatives/Vacuum/Divisibility.lean#L232); line 232; class (iii); supplementary: False.

```lean
theorem norm_jet_minorProd_jetSeries_le
    {f : 𝒮 ((stdSpace (E P s) n).hom (stdSpace (E P s) n'))} {c : ℂ} (hp_nonsplit : chiK P.d p ≠ 1)
    (hf : f ∈ standardData ((stdSpace (E P s) n).hom (stdSpace (E P s) n')) 1) (hc : ‖ιₚ c‖ ≤ 1)
    (i' : WeylIndex n' κ) (y : P.Φ s → n → ℕ → valRingCp p) :
    let N : ℕ := card n'
```

**Finite consequence:** A divisibility certificate in O_L/(p^h) for the explicitly coded finite minor-product derivative, with enough precision for the asserted lower valuation.

**Remaining obligation:** The finite shadow is arithmetic, but the source statement is about original analytic CM jets and completed-field coefficients.

## E07: New.GaloisRep.sphericalCompat_of_odd

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/Lib/GaloisRep/Main/OddRank.lean#L418); line 418; class (iii); supplementary: False.

```lean
lemma New.GaloisRep.sphericalCompat_of_odd {ℓ : ℕ} [ThePrime ℓ] [PadicIso ℓ] {E : Type} [Field E]
    [EmbeddedNumberField E] [CMType E] [HasPrimitiveRoot5040 E] {a : ℕ} (ha : Odd a)
    (w : FinPlace E) :
    SphericalCompat (ℓ := ℓ) E (Fin a) a w := by
```

**Finite consequence:** Bounded finite-quotient representation/pseudorepresentation tables attached to the actual finite Hecke data and required local conditions.

**Remaining obligation:** Builds representations over quadratic steps for every T and glues open-subgroup representations; no effective stage or quotient-size bound is returned.

## E08: New.GaloisRep.sphericalCompat_std

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/Lib/GaloisRep/Main/AllRanks.lean#L465); line 465; class (iii); supplementary: False.

```lean
lemma New.GaloisRep.sphericalCompat_std {ℓ : ℕ} {E n : Type} [ThePrime ℓ] [PadicIso ℓ] [Field E]
    [EmbeddedNumberField E] [CMType E] [Fintype n] [DecidableEq n] [Nonempty n]
    [WeilData E] (w : FinPlace E) : SphericalCompat (ℓ := ℓ) E n (card n) w := by
```

**Finite consequence:** Finite compatible representations with Hecke polynomial identities at the finite Frobenius classes consumed downstream.

**Remaining obligation:** Uses attached representations and density of most Frobenii. Arbitrary finite representation tables do not establish attachment to the actual Hecke data.

## E09: exists_isMainSummand_descentPair

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/GaloisRepresentations/RowsFromEigensystems.lean#L480); line 480; class (iii); supplementary: False.

```lean
theorem exists_isMainSummand_descentPair {ℓ : ℕ} [ThePrime ℓ] (ι : PadicIso ℓ)
    {p : FinPlace D.E × ℕ → ℂ}
    (h_ne_bot : D.goodForms (D.spaceW D.m) ⊓ D.eigenPart (D.spaceW D.m) p ≠ ⊥) (j : D.LiftIndex) :
    ∃ T : GalRep ℓ D.E D.RowIndex,
      IsMainSummand (D.descentPair TameChar.one j) (fun (w : FinPlace D.E) (i : ℕ) ↦ p (w, i))
        T := by
```

**Finite consequence:** For every selected finite eigensystem, finite main-summand matrices, reduction/semisimplification certificates, and the required local relation tables.

**Remaining obligation:** Obtains an attached representation from sphericalCompat_std. Coefficient-ring, finite quotient and local-condition bounds are not supplied.

## E10: finite_selmerModule

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/Selmer/OneSystem.lean#L147); line 147; class (iii); supplementary: False.

```lean
theorem finite_selmerModule {a : O} [Finite (QuotSpan a)] (ha : a ∣ ℓ ^ M)
    (hρ : IsLocallyConstant (reduceModPow ℓ M ρ)) (hS : S.Finite)
    (L : Set (Gal(Ω/E) →₀ Matrix n n O)) : Finite (selmerModule ρ S L (QuotSpan a)) := by
```

**Finite consequence:** A finite common quotient containing every cocycle under consideration, plus exact finite linear conditions.

**Remaining obligation:** Finiteness of continuous cocycles unramified outside S is used without a numerical common-quotient bound. Conditional bounds are given in the audit.

## E11: exists_openNormalSubgroup_forall_eq_zero

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/Selmer/OneSystem.lean#L261); line 261; class (iii); supplementary: False.

```lean
lemma exists_openNormalSubgroup_forall_eq_zero (G' : OpenSubgroup Gal(Ω/E)) (m : ℕ) [NeZero m]
    (hS : S.Finite) :
    ∃ G'' : OpenNormalSubgroup Gal(Ω/E),
      ∀ (B : Type) [AddCommGroup B], (∀ b : B, m • b = 0) → ∀ z : Gal(Ω/E) → B,
        IsLocallyConstant z →
        (∀ g ∈ G', ∀ g' ∈ G', z (g * g') = z g + z g') →
        (∀ g ∈ inertiaAbove Sᶜ, z g = 0) →
        ∀ g ∈ G'', z g = 0 := by
```

**Finite consequence:** An explicit finite quotient on which all relevant bounded-coefficient cocycles factor.

**Remaining obligation:** An open normal subgroup is obtained from a finite set of continuous homomorphisms, with no index or coding bound.

## E12: exists_matrix_selmerAtPoint_equiv

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/Selmer/OneSystem.lean#L407); line 407; class (iii); supplementary: False.

```lean
theorem exists_matrix_selmerAtPoint_equiv (h_char_const : ∀ j : σ, IsLocallyConstant (h j))
    (hρ : IsLocallyConstant (reduceModPow ℓ M ρ)) (hS : S.Finite)
    (L : Set (Gal(Ω/E) →₀ Matrix n n O)) :
    ∃ (r k : Type) (_ : Fintype k) (A : Matrix r k (MvPolynomial σ O)),
      ∀ (O' : Type) [CommRing O'] (e : O →+* O') (x : σ → O'),
        Nonempty (selmerAtPoint ℓ M h ρ S L e x ≃ₗ[O']
          matrixKernel (A.map (eval₂Hom e x)) (QuotSpan (ℓ ^ M : O'))) := by
```

**Finite consequence:** A bounded finite matrix over a marked finite coefficient ring, whose kernel is the finite Selmer system.

**Remaining obligation:** Columns are existentially finite and rows are an arbitrary type; complete relation-row enumeration is not bounded.

## E13: New.Selmer.exists_isAuxPrimeDataAt

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/Selmer/AuxiliaryPrimes.lean#L317); line 317; class (iii); supplementary: False.

```lean
lemma New.Selmer.exists_isAuxPrimeDataAt {E : Type} [Field E]
    [EmbeddedNumberField E] [NumberField.IsCMField E] {ℓ : ℕ}
    [ThePrime ℓ] (N : ℕ) (S : Finset (FinPlace E)) {R : Set (FinPlace E)} (hR_fin : R.Finite)
    {z : Gal(Ω/E)} {W : Set Gal(Ω/E)}
    (hz_mem : z ∈ normalClosure (inertiaAbove (R \ (Set.conjClosure S ∪ placesDividing E ℓ))))
    (hW : W ∈ nhds z) :
    ∃ P : FinPlace E, P ∉ R.conjClosure ∧
      P.q.Prime ∧
      ∃ auxData : AuxPrimeData E (ℓ ^ N),
        -- (a)
        auxData.frob ∈ W ∧ auxData.character auxData.frob = 1 ∧
        -- (b)
        ∀ T : Set (FinPlace E), T ⊆ ↑S ∪ placesDividing E ℓ → IsAuxPrimeDataAt T P auxData := by
```

**Finite consequence:** A bounded prime with a prescribed finite Frobenius conjugacy class, together with finite ray-class character and auxiliary-prime certificates.

**Remaining obligation:** Uses S-unit generators, roots, an open subgroup, and qualitative Chebotarev; no prime norm bound is returned.

## E14: exists_twistPolynomials

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/Selmer/Line.lean#L646); line 646; class (iii); supplementary: False.

```lean
theorem exists_twistPolynomials (T : ∀ i : ι, SelmerDatum ℓ S₀ g₀ O.val (n i))
    (Y : κ → StickelbergerSystem ℓ S₀ g₀) [Finite ι] [Finite κ]
    (hg₀ : g₀ ∈ inertiaAbove (S₀ \ placesDividing E ℓ)) {M : ℕ} (hM : IsTorsionLevel T M) :
    ∃ s₀ : ℕ, 1 ≤ s₀ ∧ ∀ r : ℚ≥0, 0 < r → s₀ * r < 1 →
      ∀ᶠ N : ℕ in atTop, Nonempty (TwistPolynomials T Y s₀ r N) := by
```

**Finite consequence:** Explicit s0, coefficient system and polynomial degrees/heights; for N at least max(M+1,ceil(M/r),ceil(Mprime/r)), the displayed finite certificate exists.

**Remaining obligation:** s0=2*c*(1+s), but the descent bound s and finite system are unbounded existentials; the final eventual-in-N arithmetic is easy once supplied.

## E15: exists_lt_mul_sum_radiusExponents

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/Selmer/RootsOfUnity.lean#L97); line 97; class (iii); supplementary: False.

```lean
lemma exists_lt_mul_sum_radiusExponents {ρ : ℚ≥0} {δ : ℝ≥0} (hρ : 0 < ρ) (B : ℝ≥0) (hδ : 0 < δ) :
    ∃ h₀ : ℕ, B < δ * ∑ h ∈ radiusExponents ℓ ρ h₀, ((h : ℝ≥0) + 1)⁻¹ := by
```

**Finite consequence:** For rational B,delta,rho>0, H=(1+ceil(1/rho))*2^(1+floor(2*B/delta)) gives delta times the finite harmonic sum >B.

**Remaining obligation:** Source invokes divergence of the harmonic series; the audit gives an elementary explicit replacement, so this node can be removed from the genuinely open list.

## E16: exists_rootsOfUnity_ellVal_eval_le_add

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/Selmer/RootsOfUnity.lean#L474); line 474; class (iii); supplementary: False.

```lean
theorem exists_rootsOfUnity_ellVal_eval_le_add (s₀ : ℕ) {ρ : ℚ≥0} (hρ : 0 < ρ) (β : ℝ≥0) {ε : ℝ≥0}
    (hε : 0 < ε) :
    ∃ h₀ : ℕ, ∀ (σ ι : Type) [Fintype σ] [Fintype ι] (P : ι → MvPolynomial σ (intQpBar ℓ))
      (x : ι → σ → intQpBar ℓ),
      Fintype.card σ ≤ s₀ →
      (∀ (i : ι) (j : σ), (ρ : ℝ≥0) ≤ ellVal (x i j).val) →
      ∑ i : ι, ellVal (MvPolynomial.eval (x i) (P i)).val ≤ β →
      ∃ ζ : σ → intQpBar ℓ,
        (∀ j : σ, ζ j ^ ℓ ^ h₀ = 1) ∧
        (∀ j : σ, ellVal (ζ j - 1).val ≤ (ρ : ℝ≥0)) ∧
        ∀ i : ι, ellVal (MvPolynomial.eval (fun j : σ ↦ ζ j - 1) (P i)).val ≤
          ellVal (MvPolynomial.eval (x i) (P i)).val + ε := by
```

**Finite consequence:** Use delta=min(epsilon,1)/(s0+2), B=beta+1 and the E15 bound; search roots of order dividing p^H in a common cyclotomic extension.

**Remaining obligation:** The exponent bound is explicit. A bounded coefficient field and finite valuation/evaluation packet for the input polynomials are separate requirements.

## E17: exists_anticyclotomic_twist

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/Selmer/GeneralTheorem.lean#L392); line 392; class (iii); supplementary: False.

```lean
theorem exists_anticyclotomic_twist [Finite ι] [Finite κ] (hS₀ : placesDividing E ℓ ⊆ S₀)
    (hg₀ : g₀ ∈ inertiaAbove (S₀ \ placesDividing E ℓ)) {M : ℕ} (hM : IsTorsionLevel T M)
    {m : ℕ} (hm : 1 ≤ m) {ε : ℝ≥0} (hε : 0 < ε) :
    ∃ (Q : Finset (FinPlace E)) (ψ : Gal(Ω/E) →* PadicAlgCl ℓ),
      IsAuxiliary S₀ Q ∧ ∀ j ∈ Set.Icc 1 m, IsSmallTwist T Y ε Q (ψ ^ j) := by
```

**Finite consequence:** A bounded finite set of auxiliary primes and finite character tables satisfying the displayed small-twist inequalities for j<=m.

**Remaining obligation:** Still depends on finite-system/descent/auxiliary-prime bounds, despite the explicit root-of-unity exponent replacement.

## E18: exists_mFoldTwist_hasDivisibleSelmerLengthLe

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/Selmer/TwistingTheorem.lean#L369); line 369; class (iii); supplementary: False.

```lean
theorem exists_mFoldTwist_hasDivisibleSelmerLengthLe {P : Parameters} (D : Data P) (ℓ : ℕ)
    [ThePrime ℓ] (ι : PadicIso ℓ) {I : Type} [Finite I] {r : I → Type} [∀ i : I, Fintype (r i)]
    [∀ i : I, DecidableEq (r i)] {R : ∀ i : I, GalRep ℓ D.E (r i)}
    (hR : ∀ i : I, ∃ (t : ℕ) (J : (D.E →+* ℂ) → Multiset ℤ), IsMainSummandLike D t J (R i)) :
    ∃ τ : D.MFoldTwist, ∀ j : D.LiftIndex,
      let ξ : D.Twist := τ.powTwist j
```

**Finite consequence:** For each required j and summand, one finite matrix kernel count bounds normalized length; finite critical-pair valuation certificates accompany it.

**Remaining obligation:** Requires actual attached main summands, complete crystalline local relations, and marked finite coefficient fields.

## E19: crysRelations

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/LocalLoss/Basic.lean#L518); line 518; class (iii); supplementary: False.

```lean
def crysRelations : Set (Gal(Ω/E) →₀ Matrix n n O) :=
```

**Finite consequence:** An explicit finite row list over O/(p^h), with completeness against the crystalline relations actually used, or a proved safe larger kernel.

**Remaining obligation:** Relations are defined as all linear relations on crystalline cocycles of local decomposition groups; bounded rank alone does not give a computable row list.

## E20: New.Selmer.normLength_dualDefect_le_of_crystallineSizes

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/LocalLoss/CrystallineCocycles.lean#L571); line 571; class (iii); supplementary: False.

```lean
lemma New.Selmer.normLength_dualDefect_le_of_crystallineSizes {ℓ : ℕ} [hp : ThePrime ℓ]
    [Γ : GroupOverGp ℓ] [TopologicalSpace Γ] {O : CoeffRing ℓ} {L : GalLattice O Γ}
    (Q m h μ : ℕ) {G b δ η W : ℕ} {th : (O →ₐ[ℤ_[ℓ]] ℂ_[ℓ]) → Prop} {ε : (O →ₐ[ℤ_[ℓ]] ℂ_[ℓ]) → ℤˣ}
    {U U' : (O →ₐ[ℤ_[ℓ]] ℂ_[ℓ]) → Finset ℤ} (h_sizes : CrystallineSizes Q m h G b δ η W)
    (hU : ∀ g : O →ₐ[ℤ_[ℓ]] ℂ_[ℓ], FitsWindows η (-ε g) ((if th g then b else G) + δ) W (U g))
    (hU' : ∀ g : O →ₐ[ℤ_[ℓ]] ℂ_[ℓ], FitsWindows η (ε g) ((if th g then b else G) + δ) W (U' g))
    (hL : InClass ⊤ ⊥ U' L)
    (h_jumps : HasFewLowJumps L h μ η U U' ∨ ∀ g : O →ₐ[ℤ_[ℓ]] ℂ_[ℓ], U' g ⊆ Icc (-η : ℤ) 0)
    {y : NNReal}
    (hy : (10 ^ 5 * (finrank O L * (2 * crystallineLoss h b ℓ / Q * m) +
      μ * crystallineLoss h b ℓ) : ℕ) ≤ y)
    (h_open : Topology.IsOpenEmbedding Γ.overGp.toGp)
    (k : KummerChart Γ) (ζ : k.LetterRoot O) {T : ℂ_[ℓ] → Prop} {s : ℂ_[ℓ] → ℤˣ}
    (h_chart : LettersReadThick k (fun g : O →ₐ[ℤ_[ℓ]] ℂ_[ℓ] ↦ g ζ) th ε Q h T s) :
    O.normLength (dualDefect (InClass ⊤ ⊥ U) L) ≤ Γ.overGp.toGp.range.index * y := by
```

**Finite consequence:** Finite local matrices A,B with inclusion certificates and a cardinality/index inequality corresponding to normalized dual defect <= index*y.

**Remaining obligation:** The source uses crystalline lattices, completion groups and Kummer charts. A finite local-model theorem with complete relations is still needed.

## E21: exists_operator_det_clearingBound

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/FirstOrder/DenominatorBound.lean#L1208); line 1208; class (iii); supplementary: False.

```lean
theorem exists_operator_det_clearingBound {P : Parameters} {D : Data P} {ℓ : ℕ} [ThePrime ℓ]
    [PadicIso ℓ] (ϑ : D.Twist) (hϑ : IsAuxTwist (badPlaces D ℓ) ϑ.Q ϑ.invAvatar (twistError ℓ D))
    {r n : Type} [Fintype r] [DecidableEq r] [Fintype n] [DecidableEq n] {O : DescentPair D.E r n}
    {E : MonoidAlgebra ℂ (O.ChosenGL r)} {Z : Submodule ℂ O.FormV}
    (h_span : Z ≤ span ℂ {y : O.FormV | IsLiftGenerator ϑ O E Z (twistError ℓ D) y}) :
    ∃ Λ : Module.End ℂ Z,
      exp (-(finrank ℂ Z * (card r * (clearingBound D ℓ * log ℓ)))) ≤ ‖ιℓ (LinearMap.det Λ)‖ ∧
      (∀ y' : O.FormV, y' ∈ integralForms (PadicPlace.ofIso ιℓ) → O.IsOrthogonalToFalseLifts E Zᗮ y'
        →
        (Λ (Z.orthogonalProjectionOnto y') : O.FormV) ∈ integralForms (PadicPlace.ofIso ιℓ)) ∧
      ∀ y y' : O.FormV, (∀ j : PadicPlace ℓ, y ∈ integralForms j) →
        y' ∈ integralForms (PadicPlace.ofIso ιℓ) → O.IsOrthogonalToFalseLifts E Zᗮ y' →
        ‖ιℓ (inner ℂ y (Λ (Z.orthogonalProjectionOnto y') : O.FormV))‖ ≤ 1 := by
```

**Finite consequence:** A matrix Lambda in a marked common coefficient packet, with determinant valuation bound and integral-image/pairing checks on bounded spanning columns.

**Remaining obligation:** The finite determinant consequence is clear, but the operator is constructed from the preceding Selmer/local comparison machinery and infinite Hecke data.

## E22: denominatorLe_clearingBound

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/FirstOrder/DenominatorBound.lean#L1283); line 1283; class (iii); supplementary: False.

```lean
theorem denominatorLe_clearingBound {P : Parameters} {D : Data P} {ℓ : ℕ} [ThePrime ℓ]
    (ι : PadicIso ℓ) (ϑ : D.Twist)
    (hϑ : IsAuxTwist (badPlaces D ℓ) ϑ.Q ϑ.invAvatar (twistError ℓ D))
    {r n : Type} [Fintype r] [DecidableEq r] [Fintype n] [DecidableEq n] {O : DescentPair D.E r n}
    {E : MonoidAlgebra ℂ (O.ChosenGL r)} {Z : Submodule ℂ O.FormV}
    (h_span : Z ≤ span ℂ {y : O.FormV | IsLiftGenerator ϑ O E Z (twistError ℓ D) y}) :
    DenominatorLe ι.ιℓ O E Z (clearingBound D ℓ * log ℓ) := by
```

**Finite consequence:** The finite Lambda certificate E21, in the interface needed by the selected good-lift matrices.

**Remaining obligation:** DenominatorLe quantifies over all integral forms and all p-adic embeddings; a finite spanning/basis packet must justify the restriction.

## E23: New.Selmer.exists_mFoldTwist_hasDenominatorsLe

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/FitTwistsExist.lean#L475); line 475; class (iii); supplementary: False.

```lean
lemma New.Selmer.exists_mFoldTwist_hasDenominatorsLe {P : Parameters} (D : Data P) {ℓ : ℕ}
    [ThePrime ℓ] (ι : PadicIso ℓ) :
    ∃ τ : D.MFoldTwist, ℓ.Coprime τ.normQ ∧
      (∀ (j : D.LiftIndex) (p : D.CriticalPair) (s : ℤˣ), p.IsRamified →
        ‖ι.ιℓ (p.ratio (τ.powTwist j) s)⁻¹‖ ≤ exp (twistError ℓ D * log ℓ)) ∧
      ∀ j : D.LiftIndex, D.HasDenominatorsLe ι.ιℓ (τ.powTwist j) j (clearingBound D ℓ * log ℓ +
        padicValNat ℓ (Nat.card (StdClasses (n := Unit) D.chosenLevel)) * log ℓ) := by
```

**Finite consequence:** A bounded twist certificate with all finite good-lift and main-pair denominator certificates at one marked prime/embedding.

**Remaining obligation:** The set of all nonzero Hecke eigensystems is finite but chosen as a set of infinite functions; an effective finite Hecke algebra presentation is missing at this interface.

## E24: New.exists_isRegularFamily

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/FitTwistsExist.lean#L517); line 517; class (iii); supplementary: False.

```lean
lemma New.exists_isRegularFamily {P : Parameters} (D : Data P) :
    ∃ θ : PrimePadicIso → D.MFoldTwist, D.IsRegularFamily θ := by
```

**Finite consequence:** A finite list of necessary prime/embedding certificates together with a uniform omitted-prime estimate, or a fixed algebraic-scalar product-formula certificate.

**Remaining obligation:** Choice is over every prime and every C-to-Qpbar isomorphism. Finiteness of a single scalar packet does not itself bound a family depending on the prime.

## E25: heightLe_liftDeterminant_ratio

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/OneLift/LiftVolumeHeight.lean#L603); line 603; class (iii); supplementary: False.

```lean
lemma heightLe_liftDeterminant_ratio {θ : PrimePadicIso → D.MFoldTwist} (hθ : D.IsRegularFamily θ)
    (j : D.LiftIndex) :
    HeightLe (D.targetDim * (D.k * (D.logB * D.denominatorBudget - D.directionAmount)))
      fun ι : PrimePadicIso ↦ D.liftDeterminant 1 j / D.liftDeterminant (θ ι) j := by
```

**Finite consequence:** A rationally rounded finite height/product-formula inequality for the selected determinant ratio, backed by a marked common algebraic packet.

**Remaining obligation:** Uses all complex automorphisms and all p-adic isomorphisms through HeightLe; the parent core audit treats the subsequent algebraicity gate.

## S01: exists_normalizedSourceJet_polynomial

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Derivatives/FormalGroup/FiniteNormalizedJet.lean#L118); line 118; class (iii); supplementary: True.

```lean
theorem exists_normalizedSourceJet_polynomial {δ : 𝓞 P.K} {N : ℕ} (hδ : δ ≠ 0)
    (hN : δ * conj (δ : ℂ) = N) {f : 𝒮 V} (hf : f ∈ standardData V δ) (B : ℕ) :
    ∃ (J : Type) (_ : Fintype J) (u : J → n → P.E s) (m : J → ℕ),
      IsResolution u m ∧
      (∀ j : J, finiteImage (u j) ∈
        integralAfter (1 : 𝓞 P.K) fun v : FinPlace (P.E s) ↦ ↑p ∈ v.asIdeal) ∧
      ∃ G : MvPolynomial J (valRingCp p),
        (∀ a ∈ G.support, a.degree < B) ∧
        AgreesBelow B ((V.jetSeries (star (δ : ℂ) * P.d * P.jetScale s) f).map ιₚ)
          (P.cmCurve.normalizedJetPolynomial
            (ιₚ ((P.d : ℂ) * P.periodFactor s) • daggerForms u) m N B G) := by
```

**Finite consequence:** Finite polynomial equality below degree J with a marked, degree-bounded coefficient packet.

**Remaining obligation:** Finite support does not bound the degree or code size of the O_Cp coefficients or the resolution data.

## S02: exists_integral_prime_power_representatives

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Derivatives/FormalGroup/FiniteNormalizedJetResidue.lean#L22); line 22; class (iii); supplementary: True.

```lean
theorem exists_integral_prime_power_representatives {I : Type*} [Finite I]
    (x : I → valRingCp p) (h : ℕ) :
    ∃ (L : IntermediateField ℚ_[p] (PadicAlgCl p)) (_ : Module.Finite ℚ_[p] L)
      (a : I → L) (ha : ∀ i, ((a i : PadicAlgCl p) : ℂ_[p]) ∈ valRingCp p),
      ∀ i, (p : valRingCp p)^h ∣ x i - ⟨_, ha i⟩ := by
```

**Finite consequence:** Given a finite coefficient field of degree d<=Binput, residues have codes <(p^h)^(d*m).

**Remaining obligation:** A bound depending only on p,h,m is impossible; the audit proves this using a Teichmueller lift of arbitrarily large residue degree.

## S03: exists_finite_linear_solution_of_valuation_domain

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Derivatives/FormalGroup/FiniteJetLinearDescent.lean#L69); line 69; class (iii); supplementary: True.

```lean
theorem exists_finite_linear_solution_of_valuation_domain
    [IsDomain A] [ValuationRing A] [IsDomain B] [IsLocalRing B] [FaithfulSMul A B]
    [IsLocalHom (algebraMap A B)] {I J : Type*} [Fintype I] [Fintype J]
    (C : I → J → A) (v : J → A) (w : I → B)
    (h : ∀ j, ∑ i, w i * algebraMap A B (C i j) = algebraMap A B (v j)) :
    ∃ u : I → A, ∀ j, ∑ i, u i * C i j = v j := by
```

**Finite consequence:** If finite C and v lie in O_L and the system has an integral solution in O_Cp, it has one in O_L; reduce to a bounded residue search.

**Remaining obligation:** This is faithful-flat descent over actual valuation domains, not yet an internal PRA algorithm. It removes auxiliary witness extension degrees only after the source coefficients and v are marked in L.

## S04: padicResidueTableWord_lt

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Derivatives/FormalGroup/FiniteJetResidueTableCode.lean#L43); line 43; class (i); supplementary: True.

```lean
theorem padicResidueTableWord_lt (h D : ℕ) (hh : 0 < h)
    (hD : finrank ℚ_[p] L ≤ D) : padicResidueTableWord L h < (p^h)^(D^3) := by
```

**Finite consequence:** Multiplication-table code <(p^h)^(D^3) if [L:Qp]<=D, with exact digit readback.

**Remaining obligation:** Finite arithmetic shadow is explicit; source is an ordinary Lean theorem over an already supplied finite local field.

## S05: translatedX_jet_coefficient_succ

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Derivatives/FormalGroup/FiniteJetRecurrence.lean#L38); line 38; class (i); supplementary: True.

```lean
theorem translatedX_jet_coefficient_succ (n : ℕ) :
    coeff (n+1) (taylorVia ιₚ C.translatedX) * (n+1 : ℂ_[p]) =
      2 * coeff n (taylorVia ιₚ C.translatedY) + ιₚ C.a₁ * coeff n (taylorVia ιₚ C.translatedX) := by
```

**Finite consequence:** Finite Taylor coefficient recurrence after denominator clearing; companion recurrences for Y,g,theta are in the same file.

**Remaining obligation:** Initial a1,g2 and identification with actual CM jets need a bounded field packet.

## S06: exists_curveJetLocalCoefficientField

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/Lib/CM/FiniteCurveJetLocalField.lean#L57); line 57; class (iii); supplementary: True.

```lean
theorem exists_curveJetLocalCoefficientField :
    ∃ E : IntermediateField ℚ_[p] ℂ_[p], Module.Finite ℚ_[p] E ∧
      Module.finrank ℚ_[p] E ≤ 24 * Fintype.card (ClassGroup (𝓞 (QuadField d))) ∧
      ∀ i : ℕ, (PowerSeries.coeff i (taylorVia ιₚ C.θ)) ∈ E ∧
        (PowerSeries.coeff i (taylorVia ιₚ C.translatedX)) ∈ E ∧
        (PowerSeries.coeff i (taylorVia ιₚ C.translatedY)) ∈ E := by
```

**Finite consequence:** Actual curve jet coefficients lie in one local field of degree <=24*h, where h is the quadratic class number.

**Remaining obligation:** Degree-only existence is useful but does not provide a defining polynomial, integral basis, coefficient algorithms or height bound.

## S07: exists_torsionTheta_localCoefficientField

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/Lib/CM/FiniteTorsionJetField.lean#L64); line 64; class (iii); supplementary: True.

```lean
theorem exists_torsionTheta_localCoefficientField {p : ℕ} [Fact p.Prime] [PadicPlace p] (Ω : ℂ)
    (hΛ : ∀ {z : ℂ}, z ∈ C.latticeModule ↔ ∃ a ∈ quadInt d, Ω * a = z)
    (S : Finset (QuadField d)) (N : ℕ) (hN : 0 < N)
    (hS : ∀ s ∈ S, (N : ℂ) * (s : ℂ) ∈ quadInt d) (B : ℕ) :
    ∃ E : IntermediateField ℚ_[p] ℂ_[p], Module.Finite ℚ_[p] E ∧
      finrank ℚ_[p] E ≤ (24 * Fintype.card (ClassGroup (𝓞 (QuadField d)))) * (2*N^2)^2 ∧
      ∀ s ∈ S, ∀ i < B,
        PowerSeries.coeff i (taylorVia ιₚ (C.twistedTranslate 1 (s * Ω) C.θ)) ∈ E := by
```

**Finite consequence:** Actual finite shifted theta coefficients lie in one local field of degree <=24*h*(2*N^2)^2.

**Remaining obligation:** Uses a finite orbit argument; a computable marked field and integral-coefficient packet are still needed.

## S08: card_finiteReducedRows_le

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/Selmer/FiniteReducedRows.lean#L49); line 49; class (i); supplementary: True.

```lean
theorem card_finiteReducedRows_le (A : Matrix r k Q) [Finite Q] :
    Nat.card (finiteReducedRows A) ≤ Nat.card Q ^ Fintype.card k := by
```

**Finite consequence:** For k columns over finite Q, at most |Q|^k distinct rows occur, with unchanged kernel.

**Remaining obligation:** Set.range cardinality is not a bounded algorithm deciding which rows occur; source row-membership witnesses are unbounded.

## S09: exists_finite_reduced_selmer_system

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/Selmer/SelmerReducedSystem.lean#L25); line 25; class (iii); supplementary: True.

```lean
theorem exists_finite_reduced_selmer_system (hChar : ∀ j : σ, IsLocallyConstant (h j))
    (hρ : IsLocallyConstant (reduceModPow ℓ M ρ)) (hS : S.Finite)
    (L : Set (Gal(Ω/E) →₀ Matrix n n O)) :
    ∃ (r k : Type) (_ : Fintype k) (A : Matrix r k (MvPolynomial σ O)),
      ∀ (O' : Type) [CommRing O'] [Finite (QuotSpan (ℓ ^ M : O'))]
        (e : O →+* O') (x : σ → O'),
        let Q := QuotSpan (ℓ ^ M : O')
```

**Finite consequence:** Kernel equivalence after reducing to <=|Q|^k distinct rows.

**Remaining obligation:** The actual column count k, coefficient field and complete range membership remain unbounded.

## S10: selmer_evaluated_residue_word_reads

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/Selmer/SelmerResidueWords.lean#L24); line 24; class (i); supplementary: True.

```lean
theorem selmer_evaluated_residue_word_reads
    (O : CoeffRing ℓ) (K : FiniteGaloisIntermediateField ℚ_[ℓ] (PadicAlgCl ℓ))
    (hK : ∀ x : PadicAlgCl ℓ, x ∈ O.val ↔ ‖x‖ ≤ 1 ∧ x ∈ K.toIntermediateField)
    (A : Matrix r k (MvPolynomial σ R)) (e : R →+* ↑O) (x : σ → ↑O)
    (slots : Fin m → r × k) (h : ℕ) (hh : 0 < h) :
    let L := K.toIntermediateField
```

**Finite consequence:** Given actual field K and m selected entries, word <(ell^h)^(m*[K:Qell]) with exact readback.

**Remaining obligation:** This encodes supplied entries; it does not construct K or a complete finite row set.

## S11: selmerCoefficientQuotientEquiv

[Source](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/Selmer/SelmerIntegralCoefficientMap.lean#L58); line 58; class (iii); supplementary: True.

```lean
def selmerCoefficientQuotientEquiv (O : CoeffRing ℓ)
    (K : FiniteGaloisIntermediateField ℚ_[ℓ] (PadicAlgCl ℓ))
    (hK : ∀ x : PadicAlgCl ℓ, x ∈ O.val ↔ ‖x‖ ≤ 1 ∧ x ∈ K.toIntermediateField) (h : ℕ) :
    QuotSpan (ℓ ^ h : ↑O) ≃+* PadicResidueQuotient K.toIntermediateField h := by
```

**Finite consequence:** Identify the given coefficient quotient with the integral-closure quotient in a supplied finite local field.

**Remaining obligation:** The existence and effective presentation of that actual field are inputs.

