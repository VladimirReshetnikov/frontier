# Mathematical review record

## Scope

A separate proof-development/review pass read the complete draft of `paper.tex` and checked the mathematical assertions against the finite estimates. This is a human-readable mathematical review, not Lean verification or a claim of independent worldwide priority.

## Findings

No invalid implication or missing substantive hypothesis was found in the main theorem and its proof.

The following points were checked explicitly:

- **Message quantifiers and ties.** For each fixed linear design, translating all candidates preserves likelihoods and uniform tie-breaking. The stated decoder has equal error for every message even when the design is not injective. An ensemble-average achievability bound therefore supplies a deterministic design meeting the maximum-message requirement.
- **Characteristic two.** The definition of alternating matrices includes zero diagonal. The rank is even, the mixture law uses only linear algebra, and the coefficient formula uses upper-triangular exterior coordinates without division by two.
- **Exact rank count and coarse count.** The nonsingular-form recurrence and quotient-by-radical count give the displayed formula. The factorization `H=X J_r X^T` gives the coarse `q^(nr)` bound for even r.
- **Noise with zero masses.** Likelihood ratios are evaluated only on the actual positive-probability support. Every accepted competitor in the change-of-measure identity also has positive probability. No division by zero is needed.
- **Low-rank alternatives.** The square-root likelihood estimate gives the rank-dependent contraction. The exceptional family has subexponential size at a logarithmic rank cutoff, whereas the likelihood-comparison probability decays exponentially in the number of observations.
- **High-rank alternatives.** The argument uses a pointwise domination bound for each competitor and a union bound. It never assumes independence among competing messages.
- **Adaptive converse.** With fixed length and independent random seeds conditioned on, each message/output transcript determines its residual noise transcript. The low-information counting proof is valid for arbitrary adaptive field-valued functions. It does not cover variable stopping times, and the draft says so.
- **Lattice effects.** Berry--Esseen bounds intervals of fixed length, including atoms. Half-open partitions in the exponential-tail estimate avoid double counting. Inclusive threshold conventions in the converse are valid directly, without an unstated continuity assumption.
- **Third-order term.** The square-root likelihood-volume saving produces the threshold `D - (1/2) log_q N`. Threshold smoothing costs order `N^(-1/2)`. Inverting at a fixed nontrivial error quantile gives the displayed square-root term and `-(log_q D)/(2C)`, with bounded additive remainder. Padding/discarding observations provides the monotonicity needed outside the local quantile neighborhood.
- **Random-design conclusion.** The universal per-design lower bound plus the ensemble upper bound yields the stated L1 estimate and convergence in probability. The draft correctly avoids asserting a uniform bounded third-order sample remainder for every typical design.
- **Nonsingular promise.** The number of nonsingular alternating forms is a fixed positive asymptotic fraction of all forms. Replacing the logarithm of the message count by `D+O(1)` preserves the expansion.
- **Rectangular extension.** The assumed `min(a,b)/log(ab) -> infinity` ensures `(a+b)log(ab)=o(ab)`, so the low-rank exceptional term is exponentially small. Rank-one differences use the strict contraction rho_1.
- **Symmetric bilinear extension.** The proof uses known two-vector bilinear values, so the stated distinction from single-vector quadratic values in characteristic two is correct.
- **Zero information variance.** The noise is uniform on its positive support; direct counting gives the claimed capacity term with bounded additive remainder, without a Gaussian or logarithmic correction.

## Presentation corrections identified

1. The supplied numerical program uses `q^D` as a harmless upper bound for the high-rank competitor count `M_R` whenever that sector is nonempty. The paper should explicitly mention this relaxation rather than imply that the program evaluates the exact count.
2. The supplied numerical program's converse is a fractional Hamming-ball packing bound. The first reviewed draft instead described maximizing the information-threshold converse. The paper and figure caption should be aligned with the actual program; the root author was already adding the packing argument.
3. Optional wording: "distance between images of distinct messages" makes clear how collisions are treated in the minimum-distance remark.

These are numerical-description/wording issues; they do not alter the main proof.

## Verification boundary

The finite arithmetic program was run and passed over GF(2), GF(3), and GF(4), including extension-field characteristic two and noise laws with zero masses. Those checks support the algebraic identities and implementations but do not substitute for the asymptotic argument.

No new proof-assistant certification, efficient decoding result, adversarial-error guarantee, or comprehensive novelty certification is supplied by this review.


## Follow-up review of the revised numerical section

The revised draft now explicitly records the replacement of M_R by q^D in the auxiliary numerical program and includes a fractional noise-mass packing converse. I checked that proposition's proof: for each fixed message, the adaptive transcript law is a permutation of the noise masses; optimizing the positive-part threshold bound gives the stated fractional partial sum. This resolves the first two presentation issues above.

The new exact endpoint program `code/certify_endpoints.py` was run successfully. Its common denominator and rank-dependent terms were checked against the finite theorem:

- high-rank denominator: `10^N * 2^[N(R+1)] = 5^N * 2^[N(R+2)]`;
- low-rank overlap: `rho_r=(4*2^r+1)/(5*2^r)` for binary flip probability 1/10;
- exact high-rank count: `2^D - 1 - sum_{0<r<R} a_n(r)`;
- packing bound: the most probable `2^(N-D)` noise words, with the last Hamming shell partially filled.

Integer cross multiplication certifies the minimum-count brackets [2406,2411] for n=50 and [9532,9536] for n=100, at target success 9/10. The necessity bound covers all adaptive fixed-length strategies; the sufficiency bound proves existence of a deterministic bilinear design with the required success for every message. The exact certificates do not identify that design.

These rational endpoint certificates are stronger than the floating-point figures, but remain numerical consequences of the proved finite inequalities rather than a proof-assistant certification of the whole paper.


