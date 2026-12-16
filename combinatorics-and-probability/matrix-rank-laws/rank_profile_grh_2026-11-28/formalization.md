# Lean formalization plan (not compiled)

## Existing source interface

Work inside `Analysis/GeneralizedRiemannHypothesis/Lean/grh`, with the pinned Lean 4.35.0 toolchain and Mathlib revision from its manifest. Relevant existing declarations, inspected through the GitHub connector:

- `New.inner_sum_sum_eq_card_mul` — collapses a group-indexed double sum depending on `a⁻¹ * b`.
- `New.norm_sq_sum_tmul_eq_card_mul_sum` — expresses a squared tensor sum as a stabilizer mass.
- `New.orthonormal_addChar_div_sqrt` — orthogonality of the normalized finite Fourier family.
- `New.re_sum_addChar_dotProduct_mul_le` — rank-one real-part inequality with common stabilizer bound.
- `New.card_mul_sum_det_eq_zero_le` — singular-minor application.
- `LFunction_ne_zero_of_half_lt_re`, `LFunction_eq_zero_re` — Dirichlet GRH in `src/Main.lean`.

## Suggested new modules

These are proposed filenames and declaration names, not claims that such code already exists.

1. `New/Spanning/SecondMoment/RankProfile/Fourier.lean`
   - Represent an ordered frame as a full-column-rank matrix, or a linear map `Fin r → k` to `Fin n → k` with injectivity proof.
   - Vectorize the matrix space using the product index `Fin n × Fin r`.
   - Reuse finite Fourier orthogonality for this index. Define the unnormalized Fourier map and establish the squared-norm scaling by `q^(n*r)`; a tensor identity extends it to Hilbert-valued arrays.
   - Prove `rankModeFactorization`: every nonzero `k × m` matrix has a rank factorization `U * V.transpose` with full-column-rank factors, using bases of its image. Verify the pairing identity explicitly with finite matrix sums.
2. `.../RankProfile/Gram.lean`
   - Given `hu : ∀ a b, ⟪u a, u b⟫_ℂ = μ (a⁻¹ * b)`, define arrays by summing `u` on frame fibers.
   - Prove the double-sum identity and both norm equalities as in the original rank-one lemma, but with frame-valued indices and without replacing the two masses by a common maximum.
   - For ordinary independent sources, use real scalar mass arrays and derive the same identities without the `|G|` factor.
3. `.../RankProfile/Haar.lean`
   - Count ordered independent frames by extending one vector at a time.
   - Establish the finite Gaussian-binomial identity from the hyperplane recurrence, then the Möbius indicator of zero kernel.
   - Compute the sum of the Fourier kernel over full-rank frames using orthogonality on the annihilator of each subspace. Only the full subspace contributes when the frequency frame has full rank.
   - Define the constant projection on the full-frame support, subtract it, and prove mixed terms vanish. Apply Cauchy–Schwarz to the residuals. This is the key new lemma, equation (8) of the paper.
4. `.../RankProfile/Distribution.lean`
   - Define normalized squared L2 distance on finite probability mass functions and establish Parseval with the chosen normalization.
   - Partition rank-r matrices by image and transpose image. For each pair of subspaces, exhibit a bijection of the fiber with `GL_r`.
   - Double-count fixed r-subspaces to get Gaussian-binomial moments, then sum the squared rank-mode estimates.
   - Derive TV bounds using Cauchy–Schwarz and the count of rank-r matrices.
5. `.../RankProfile/Sharpness.lean`
   - Specialize to `ZMod 2`. The normalized real Fourier operator is an involutive isometry.
   - Prove `dim(V_F ∩ J⁻¹ V_F) ≥ 2*|F| - 2^(n*r)`, using the dimension formula for subspaces.
   - Choose a nonzero intersection vector; show both it and its Fourier image have zero sum by evaluating the transform at zero.
   - Perturb uniform mass by a sufficiently small positive real scalar and lift the frame probabilities uniformly across fibers. Prove equality in the centered mode bound.
6. `.../RankProfile/Applications.lean`
   - For GL sources count equal-sized fibers and bound collision by maximum atom.
   - For symplectic sources first formalize extension of isometries between subspaces via symplectic bases and the frame orbit counting lower bound; this is separable from Fourier analysis.
   - For the prime theorem import `Main` and a formal uniform explicit formula for prime character sums. A theorem of this exact uniform form has not been located or verified in the local source. This analytic dependency must be formalized or separately imported; do not hide it in an axiom or `sorry` in a claimed finished proof. The remainder is CRT, Walsh Parseval, conditioning in TV, and asymptotic estimates.

## Acceptance criteria

Run `lake build` and `#print axioms` on the new theorem statements, plus kernel replay if available. The finite-group part must not import any RH/GRH conclusion. Verify the prime theorem uses only Dirichlet GRH and standard mathematical inputs. The supplied Python checks may serve as test vectors but are not kernel proofs. This plan intentionally uses prose rather than untested Lean syntax falsely presented as executable formalization.
