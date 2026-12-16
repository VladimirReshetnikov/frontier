# Bounded novelty and source audit

Prepared for the stretched-exponential cancellation report.
Repository snapshot: **VladimirReshetnikov/ProveIt, commit d82bea5f4ce8299ab971c78277d2fa423b06ed6b**.
All repository paths below are relative to that snapshot.

## Closest existing results actually inspected

1. **Analysis/GeneralizedRiemannHypothesis/docs/incoming/grh_sharp_logarithmic_cutoff.zip**
   - Git blob: 0ad0cbfc320c9ae2e866170b3ea8e5401156a71d.
   - Member read: logarithmic_cutoff/logarithmic_cutoff.tex (full mathematical statement and proofs of upper bound and obstruction).
   - It already proves that polynomial-growth functions with a local analytic unilateral Laplace germ have a common positive average with arbitrary inverse-power accuracy in [T,T+C log T].
   - It already allows polynomially growing coefficients and compression to at most d+1 observations.
   - It already proves the universal schedule criterion h(T)/log T -> infinity for inverse-power tolerance, using one bounded integrable entire high-pass signal.
   - Its closing further-question item at source line 296 explicitly asks for the optimal scale for errors exp(-T^theta), 0<theta<1, and explains why its inverse-square interference bound does not settle this.
   - That exact open direction is the target of the new construction. The new upper bound alone is not the novelty.
   - Immutable archive: https://github.com/VladimirReshetnikov/ProveIt/blob/d82bea5f4ce8299ab971c78277d2fa423b06ed6b/Analysis/GeneralizedRiemannHypothesis/docs/incoming/grh_sharp_logarithmic_cutoff.zip

2. **Analysis/GeneralizedRiemannHypothesis/docs/incoming/logarithmic_window_cancellation_2026-11-28.zip**
   - Git blob: ee7eaa95f2daaf10fafa614755421c4cb31014cd.
   - Members read: logarithmic_window_cancellation/report.tex, sections/upper.tex, README.md, with the lower construction also cross-checked against item 1.
   - It gives a completely explicit sinc-power average of radius 8n/r and the error
     E(T,n) = (3rM/16)(8n/(rT))^n + 3C 2^(m+1) (1+T)^m 4^(-n).
   - Choosing n proportional to T^theta immediately yields exp(-T^theta) accuracy in radius O(T^theta), because n/T -> 0.
   - It also already proves exact sample counts d+1 for measurable families and d for continuous families, with optimality examples.
   - Those upper bounds and node counts must be credited, even if a different proof of the upper bound is supplied.
   - Immutable archive: https://github.com/VladimirReshetnikov/ProveIt/blob/d82bea5f4ce8299ab971c78277d2fa423b06ed6b/Analysis/GeneralizedRiemannHypothesis/docs/incoming/logarithmic_window_cancellation_2026-11-28.zip

3. **Analysis/GeneralizedRiemannHypothesis/docs/incoming/sharp_prime_balance.zip**
   - Git blob: 48266c86f189ea9056138f92da826e6fd05d3485.
   - Relevant members inspected: positive_balance/sections_laplace.tex, sections_main.tex, sections_fourier.tex, README.md and formalization notes.
   - It already has common local-Laplace positive averaging with Gaussian localization, logarithmic windows, and finite positive quadrature. Its main arithmetic balancing conclusions concern more structured prime-error vectors.
   - No stretched-exponential single-function obstruction or universal h/T^theta classification was found in the relevant material.

4. **Analysis/GeneralizedRiemannHypothesis/Article/sections/ana.tex**
   - Git blob: 2657411277c95449b1232d2c333f61e267e81b05.
   - Entire file retrieved; relevant Auxiliary windows subsection, lines 2334-2455, read.
   - Existing theorem ana:thm:window gives common truncated Gamma averages in [t,Lt] with exp(-gamma t) accuracy under exponential growth and holomorphy on a neighborhood of a closed tangent disc.
   - Existing theorem ana:thm:schedule gives H(t)/t -> infinity for all functions in a stronger polar class, with lower witness exp(-delta t).
   - This is a different analytic class and accuracy regime. The new local-germ class allows imaginary-axis spectral singularities away from zero and only polynomial growth.
   - Immutable source: https://github.com/VladimirReshetnikov/ProveIt/blob/d82bea5f4ce8299ab971c78277d2fa423b06ed6b/Analysis/GeneralizedRiemannHypothesis/Article/sections/ana.tex

5. Other currently arriving reports were checked at least by title/inventory, and several relevant manuscripts were extracted and inspected for overlap:
   - grh_spectral_erasure_2026-11-28.zip (blob 086acc94df366a2a934d608fe6884ee6132da0bb), full manuscript read: gap-dependent dimension/volume resilience of group-translated subspaces, not the Laplace cutoff problem.
   - grh_shrinking_phase_windows.zip (blob 306943b55686af58e698a61c79b72b48b7dbfd39), relevant statements inspected: sign and rank phenomena for Dirichlet zero multiplicities in moving phase boxes, not cancellation windows for arbitrary local Laplace germs.
   - Other extracted titles include rank_camouflage, rank_profile_grh_2026-11-28, rank_query_rigidity, prime_matrix_lifts_2026-11-28, local_prime_spectrum, prime_race_rigidity, dirichlet_magnitude_recovery, grh_optimal_translate_spanning, prime_deficit_research, euler_packets_and_fourier_forests, and prime_tours.
   - Merely listing/extracting these is not a claim that every theorem in every archive was audited.
   - The root docs/incoming/README.md was searched for relevant terms; the GRH docs recursive tree was inspected with truncated=false. Neither is an exhaustive search of the full repository.

## Direct relation to the Lean source

- src/Lib/Analytic/SignedLaplaceCutoff.lean, Git blob bab029f7b66f68a41314034f116d450a6cefdfb6:
  - New.HasAnalyticLaplaceGerm is defined at line 18.
  - New.eventually_exists_signed_gammaWindow starts at line 170.
  - It assumes common linear growth and local analytic germs for two real functions, and produces a favorable v in [a^2,a^4] for the relevant moving scalar coefficient and inverse-power error.
- src/New/Reduction/Zeros/PrimeCutoff.lean, Git blob e028db9eef508cc20b186afc3e8bb29490772c75:
  - Identifies the prime-remainder Laplace germ and specializes the signed-window statement.
- docs/guide/chapters/transform.tex, Git blob e7937da658b6038668972a67096f4420aff61330:
  - Readable transform background.
- Source paths beginning with src/ are relative to Analysis/GeneralizedRiemannHypothesis/Lean/grh/.
- No Lean kernel replay or build was performed by this audit.

## External primary antecedents checked

- A. Eremenko and D. Novikov, *Oscillation of Fourier Integrals with a spectral gap*, manuscript dated May 30, 2003; published J. Math. Pures Appl. 83 (2004), 313-365.
  Author-hosted PDF: https://www.wisdom.weizmann.ac.il/~dnovikov/Papers/fourier.pdf
  Also https://www.math.purdue.edu/~eremenko/dvi/novik1011.pdf
  The paper proves a lower density of sign changes under nonquasianalytic growth assumptions and discusses arbitrarily long intervals without sign changes. Therefore long zero-free intervals or high-pass positivity alone must not be claimed new.

- A. Eremenko, *Oscillation of functions and analytic continuation of Laplace transforms*, January 8, 2025.
  Author-hosted PDF: https://www.math.purdue.edu/~eremenko/Pdf/laplace.pdf
  This concerns analytic continuation and oscillation density. It is direct background for the local-germ interface.

- I. Chremmos, Y. Chen and G. Fikioris, *Suboscillations with arbitrary shape*, arXiv:1705.02977 (2017), DOI 10.1088/1751-8121/aa7c67.
  https://arxiv.org/abs/1705.02977
  It constructs bandpass functions approximating an analytic target on a prescribed finite interval. Our single-function, infinitely-many-intervals, location-dependent amplitude bound is the extra requirement.

Targeted web searches and the repository checks above did not establish worldwide priority. The defensible claim is that the proposed stretched-exponential schedule classification, especially its single Schwartz counterexample at infinitely many centers, answers a precise open direction in the inspected repository. No blanket originality claim is justified.

