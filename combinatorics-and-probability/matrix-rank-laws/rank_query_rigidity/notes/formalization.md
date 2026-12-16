# Proposed Lean integration plan

This is a declaration and dependency plan, not compiled Lean code. The
mathematical proof is in paper.tex. No fresh build of the ProveIt GRH project
and no Lean compilation of the theorem in this note was performed.

## Mathematical boundary

Most of the argument is finite algebra on rational signed vectors. It can be
formalized independently of zeta functions, the analytic GRH development,
and any RH/GRH theorem. The only connection to that development is a
kernel-subspace counting identity that converts return probabilities into
Gaussian-binomial moments.

Use the pinned repository snapshot recorded in source_map.json before
choosing concrete existing Lean APIs. The proposed declaration names below
are descriptive and have not been checked for naming conflicts.

## Module 1: Gaussian coefficients and inversion

Represent finite-support signed laws by vectors indexed by Fin (N+1), with
values in the rationals or reals. Define their rth moment as the finite sum
of p_d times the Gaussian coefficient [d choose r]_q.

Needed results:

1. Product formula for Gaussian coefficients, with zero outside 0 <= r <= d.
2. Flag identity [r j]_q [d r]_q = [d j]_q [d-j r-j]_q.
3. Finite q-binomial theorem and its evaluations at 1 and -1.
4. The upper-triangular Gaussian transform and its inverse.

The invertibility proof can use the explicit product identity rather than
general matrix inversion. This keeps later coordinate formulas transparent.
For finite-field applications q is an integer prime power and q >= 2.
The abstract comparison theorem can later be generalized to real q > 1.

## Module 2: Canonical signed vectors

For k <= s <= N, define h_s with one upper atom at s and alternating lower
coordinates at 0,...,k-1, exactly as in the source equation with label eq:hs.

Prove:

- Moments below k vanish; the kth moment is one.
- The positive coordinate magnitudes a_(k,j)(s) decrease with s.
- Total mass is zero, so O(s) = E(s) + 1/[s k]_q.
- O(k) = C_k and E(k)+1 = C_k.
- For s < t, half of the coordinate l1 distance is O(s)-E(t).
- The exact maximum over k <= s,t <= N is D(q,k,N).

The N=k case must be separate: the family has one member and diameter zero.
Do not apply the displayed formula for D that assumes N>k at N=k.

## Module 3: Reconstruction and comparison

Define the lower inverse vector B using the first k-1 moments. For a
nonnegative law with positive kth moment m, its tail gives a probability
vector z_s = [s k]_q p_s / m. Prove

    p = B + m * sum_s z_s h_s.

The coordinates at s >= k agree directly. The remaining coordinates agree
by finite triangular inversion. If m=0, positivity forces support below k.

For two matching moment vectors, subtract their reconstructions and use a
product coupling of the z weights. The exact signed-curve diameter proves
the comparison theorem. For sharpness, normalize the positive and negative
parts of h_k-h_N; their common kth moment is 1/D and their distance is one.

The noisy version separates the lower inverse-vector error, the kth-moment
scale error, and the difference of the two mixing measures. The inverse
column norm is C_r. This proof also handles vanishing kth moments by
assigning arbitrary weights to a zero-scaled term.

## Module 4: Positivity and the moment simplex

Set m_r = [a r]_q q^(-br), with b >= a and q >= 2. Factor each truncated
inverse coordinate into an alternating sum with consecutive-term ratio

    (q^(a-b-j) - q^(s-b)) / (q^(s+1)-1),

which lies strictly between zero and one whenever the next term is present.
Pair adjacent terms to prove positivity. The explicit vertices B+m_k h_s
then have positive lower coordinates and one positive upper coordinate.

Their tail coordinates determine the mixing weights uniquely. This proves
the entire compatible-law set is the simplex, not merely contained in it.
It also proves its exact diameter without linear programming.

## Module 5: Finite fields and query distributions

For a random b-by-a matrix, the expected number of r-planes in its kernel
is the sum, over all r-planes W, of the probability that M kills W.
This is the bridge to the original proof's kernel-counting estimates.

For realization of every compatible rank law, sample its nullity, then
uniformly sample the corresponding rank orbit. Prove bi-GL invariance;
deduce that kernel-containment probabilities agree with uniform restriction
maps through dimension k. Invert the finite subspace lattice and use
transitivity of the left GL action on maps with the same kernel.

For square explicit extremizers, identify the space with F_(q^n). Prove
the Moore evaluation map on r independent inputs is injective for every
1 <= r <= n: a nonzero polynomial of degree at most q^(r-1) cannot vanish
on a subspace with q^r elements. Equal finite cardinalities give bijectivity.
The support bounds on the two nullity laws identify the simplex endpoints.

The adaptive-query claim can be isolated as a finite decision-tree lemma:
for each consistent leaf, the event prescribes images on the span of the
queries. If its dimension is r <= k, its probability is q^(-br).

## Existing source interface

PositiveType.lean contains the stabilizer-to-matrix-coefficient estimate
re_sum_addChar_dotProduct_mul_le and the kernel-vector counting bound
card_mul_sum_det_eq_zero_le. The merged Article already supplies ordered
frame versions and factorial kernel moments. The adapter in Section 7 of
the new paper sums kernel-containment probabilities over the Grassmannian,
or divides ordered-frame counts by the cardinality of GL_r.

The new theorem needs quantitative inputs only through dimension k.
The arithmetic family in the original GRH argument has not been checked
against those new quantitative hypotheses in this work.

## Verification targets

Start by formalizing the finite comparison and simplex theorems. Their
statements are the main new contribution and need no large analytic imports.
Then add the finite-field realization and explicit extremizers. Keep the
unbounded-support extension separate because it introduces convergence of
signed-measure mixtures. The exact Python scripts provide regression
examples but do not establish kernel-checked formal validity.
