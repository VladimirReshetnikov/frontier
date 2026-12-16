# Bounded novelty and overlap audit

Date: 28 November 2026. Repository snapshot: `f35a6fac9d9d96f4bf929dbf7569bc0c8dd96278`.

## Conclusion and its limits

The inspected material contains the full-kernel Fourier comparison method, a quadratic evaluation theorem, and a critical-window theorem for Schur squares. These are substantive antecedents and are explicitly credited in the manuscript. I did not locate the manuscript's all-finite-field, all-fixed-degree evaluation-kernel theorem, its application to higher Schur powers, or its fixed-degree all-lengths maximum-rank formula in the inspected repository corpus or the targeted primary literature below.

This is a bounded overlap assessment, not a certificate of worldwide priority. An absence of matching words is not evidence sufficient to establish originality. The assessment also compares the hypotheses and conclusions of the mathematically closest reports. The justified description is a proposed new extension with a complete proof and identified antecedents. It should not be called an independently established breakthrough, a peer-reviewed result, or a Lean-verified theorem.

## What was searched

1. The materialized, blob-verified Article source at the pinned commit, especially `Article/sections/cmp.tex`, its relation-space subsection, its code applications, and its concluding problems.
2. All 52 downloaded `docs/incoming` ZIP archives represented in `audit/incoming_archive_manifest.json`. Their extracted text comprises 234 files: 89 `.tex`, 59 `.md`, and 86 `.txt`, totaling 2,498,794 Unicode characters. The manifest records the archive blob SHA-1 values. This scan covers extracted textual artifacts, not an independent visual reading of every PDF.
3. Keyword families covering Schur products/powers, Reed–Muller, tensor partition rank, polynomial evaluation kernels, higher powers, random codes, critical windows, relation criteria, evaluation, and universality. Matches were inspected in context. Abstracts and theorem statements of the closest finite-field, rank, code, and evaluation reports were separately compared.
4. Targeted web searches for random-code higher powers, the named open problem, polynomial-evaluation ranks and Reed–Muller erasures, analytic-rank/partition-rank bounds, and current Schur-square estimates. This was not a systematic bibliographic database review.

The corpus had no occurrences of Reed–Muller or the relation-criterion label. Its six occurrences of “Schur” referred to Schur complements in the symplectic report or an unrelated finite-sampling comparison; its sole “partition rank” match was the verb “partition” applied to rank-r matrices. These are useful triage facts, but the conclusion above rests also on the substantive comparisons below.

## Direct repository antecedent

The pinned `cmp.tex` subsection “Relation spaces of structured random constraints and products of codes” attributes its material to `critical_window_laws_2026-11-27`.

- `spn:thm:relation-criterion` already compares the law of the entire positioned kernel with the kernel of independent uniform equations. It assumes a uniform absolute Fourier gap and a small exceptional set of Fourier coefficients. Its proof counts subspace inclusions and applies truncated Gaussian-binomial Möbius inversion.
- `spn:thm:relation-quadratics` applies that method to arbitrary subspaces of homogeneous quadratics, in every characteristic, under `D/(m log D) → ∞`.
- `spn:thm:code-products` treats products of two random codes with prescribed intersection.
- `spn:cor:code-squares` supplies the Schur-square threshold law.
- The concluding discussion explicitly lists higher Schur powers, citing Randriambololona's Problem 23, among the remaining problems.

Immutable source: <https://github.com/VladimirReshetnikov/ProveIt/blob/f35a6fac9d9d96f4bf929dbf7569bc0c8dd96278/Analysis/GeneralizedRiemannHypothesis/Article/sections/cmp.tex>.

Thus neither positioned-kernel comparison, Gaussian moment inversion, the uniform-matrix nullity distribution, nor the quadratic special case is claimed as newly discovered here. The manuscript extends the method using a nonvanishing-mass criterion and a quantitative bound on the number of biased fixed-degree reduced polynomials. Its tensor-counting argument recovers only the dominant squarefree coefficients and works even when the characteristic is at most the degree. That is the key extra input for higher powers over all finite fields.

## Closest incoming reports

| Report | Mathematical content checked | Relationship to this manuscript |
| --- | --- | --- |
| `grassmann_return_mixing` | Sharp subspace-containment mixing from excess return probabilities of positive-type group laws; rectangular compression nullity estimates | Shares Grassmannian counting and moment inversion. Its random matrices arise from group compressions, and it does not establish the biased-polynomial count or polynomial-evaluation ensemble comparison. |
| `rank_query_rigidity` | Exact ambiguity simplex and optimal diameter for rank laws with finitely many Gaussian moments; examples from linearized polynomials and adaptive matrix-vector queries | Establishes a strong finite-moment comparison at the dimension-law level. Linearized-polynomial extremizers are different random maps from evaluation constraints on a growing multivariate fixed-degree coefficient space. No higher-Schur critical window appears. |
| `rank_camouflage` | Positive-type group laws whose lower intersection moments match the uniform law while selected self-compression rank distributions differ | Related warning about incomplete rank information; different ensemble and conclusion. |
| `rank_profile_grh_2026-11-28` | Fourier-rank profile bounds for entire matrix blocks of group compressions, including symplectic filters and prime-ratio constructions | Compares full matrix laws in a different sampling model. It contains no polynomial-evaluation kernel theorem. |
| `symplectic_universality` | Exact invariant law and critical-offset total-variation profile for compressions of uniform symplectic matrices with growing radicals | A genuine universality result, but for symplectic frames and alternating-form invariants, not low-degree evaluation rows. |
| `conic_walks` and `conic_walks (1)` | Finite-field spectral divisibility, projective evaluation dependencies, extremal conic configurations, and coordinatewise-product inequalities | Contains algebraic code/evaluation geometry but deterministic extremal statements, not random higher-power rank laws. |
| `grh_spectral_erasure_2026-11-28` | Adversarial erasure resilience for spans of representation orbits, with spectral refinements | Uses “erasure” for a different linear-algebra model; not the fixed-cardinality random erasures of Reed–Muller dual codes. |

The inspected prime-quantum-code and prime-matrix-lift reports also concern different constructions and do not supply the claimed result.

## Primary literature checked

- Hugues Randriambololona, *Linear independence of rank 1 matrices and the dimension of \*-products of codes*, arXiv:1501.05978. The author's PDF explicitly states Problem 23: for fixed power degree, estimate the probability that a random code's power has its maximum possible dimension, using the Frobenius-corrected dimension `χ_q(k,s)`. It separately asks what happens when the degree varies. The manuscript addresses the fixed-field, fixed-degree, growing-code-dimension asymptotic question; it does not settle that variable-degree question or give sharp effective constants for every finite parameter choice. <https://arxiv.org/abs/1501.05978>; <https://perso.telecom-paristech.fr/randriam/maths/dimension_produit.pdf>.
- Ignacio Cascudo, Ronald Cramer, Diego Mirandola and Gilles Zémor, *Squares of random linear codes*, IEEE Transactions on Information Theory 61 (2015), 1159–1173. This is important prior work on Schur-square saturation and exponential bounds away from the transition. <https://ir.cwi.nl/pub/28866>; DOI <https://doi.org/10.1109/TIT.2015.2393251>.
- Luka Milićević, *Polynomial bound for partition rank in terms of analytic rank*, arXiv:1902.09830, Theorem 3; and Oliver Janzer, *Polynomial bound for the partition rank vs the analytic rank of tensors*, Discrete Analysis 2020:7. These are the deep external rank bounds used by the proof, not results proved by the manuscript. The inspected Milićević PDF states the needed theorem for multilinear forms over arbitrary finite fields, with constants depending on tensor order. <https://arxiv.org/pdf/1902.09830>; <https://arxiv.org/pdf/1902.11207>; DOI <https://doi.org/10.19086/da.12935>.
- Emmanuel Abbe, Amir Shpilka and Avi Wigderson, *Reed–Muller Codes for Random Erasures and Errors*, IEEE Transactions on Information Theory 61 (2015), 5229–5252. This directly studies random evaluation-submatrix ranks and erasure capacity; it is relevant antecedent work, and the manuscript's claim is limited to the finer fixed-offset law and positioned kernel in the stated regime. <https://arxiv.org/abs/1411.4590>.
- Paul Beame, Shayan Oveis Gharan and Xin Yang, *On the Bias of Reed–Muller Codes over Odd Prime Fields*, arXiv:1806.06973. Relevant prior work on polynomial bias tails and random rank estimates. <https://arxiv.org/abs/1806.06973>.
- Siddharth Bhandari, Prahladh Harsha, Ramprasad Saptharishi and Srikanth Srinivasan, *Vanishing Spaces of Random Sets and Applications to Reed–Muller Codes*, CCC 2022, 31:1–31:14. The primary abstract gives binary evaluation independence for degree at most a small fixed multiple of the number of variables and sample size a fixed proportion below the coefficient dimension. It also derives high-order Reed–Muller erasure consequences. This covers degrees growing with the number of variables; the present theorem fixes the degree and resolves bounded additive offsets and the entire positioned kernel. Neither statement subsumes the full range of the other. <https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.CCC.2022.31>.
- Venkatesan Guruswami and Jonathan Mosheiff, *Punctured Low-Bias Codes Behave Like Random Linear Codes*, Discrete Analysis 2024:4, 38 pp. The primary text states transfer results for local coding properties and stochastic-channel performance. The manuscript appropriately distinguishes these conclusions from total-variation comparison of an entire coefficient kernel. <https://arxiv.org/abs/2109.11725>; <https://arxiv.org/pdf/2109.11725>.
- I. V. Chizhov, *A non-asymptotic estimate of the probability that a Shur–Hadamard square of long random linear code has a maximum dimension*, Prikladnaya Diskretnaya Matematika 68 (2025), 56–70. The primary journal record supplies finite-parameter Schur-square upper-side bounds. This is related recent work, not an all-degree full-kernel theorem. <https://www.mathnet.ru/php/archive.phtml?jrnid=pdm&option_lang=eng&paperid=872&wshow=paper>.
- I. V. Chizhov, *The Schur–Hadamard square of a random subcode of a random linear code over a field of characteristic 2 equals the square of the original code with high probability*, Informatika i ee Primeneniya 20(2) (2026), 2–24. This studies a random-subcode square-saturation problem. <https://www.mathnet.ru/php/archive.phtml?jrnid=ia&option_lang=eng&paperid=975&wshow=paper>.

Classical uniform finite-field matrix-rank and nullity formulas, including work of Fulman and Goldstein, supply the comparison distribution. Those formulas are stated and derived for convenience, not asserted as new.

## Appropriate novelty statement

“Using the repository's relation-space comparison method and the published polynomial analytic-rank/partition-rank theorem, we prove an all-finite-field extension to arbitrary fixed polynomial degree, uniformly over sufficiently large coefficient subspaces. We derive the resulting critical-window distribution for higher Schur powers and an all-lengths asymptotic maximum-rank formula. These statements were not located in the inspected repository snapshot or targeted literature search; priority remains subject to expert review.”

The proof review, computational checks, and this overlap audit answer different questions. None substitutes for the others, and none constitutes a formal Lean certification or external peer review.
