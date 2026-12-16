# Source comparison and provenance

**Document date: November 28, 2026**

This record identifies the repository material and primary literature compared with the accompanying paper. The comparison did not locate an identical noisy-identification theorem for the full alternating pairing ensemble. That finding is limited to the material and searches described below; it does not establish publication priority or certify a prominent open-problem breakthrough.

## 1. Pinned repository input

Repository: [VladimirReshetnikov/ProveIt](https://github.com/VladimirReshetnikov/ProveIt).

Commit: `1cc12846e422a552c874341eb0f718f426535be2`.

The principal source is [`Analysis/GeneralizedRiemannHypothesis/Article/sections/cmp.tex`](https://github.com/VladimirReshetnikov/ProveIt/blob/1cc12846e422a552c874341eb0f718f426535be2/Analysis/GeneralizedRiemannHypothesis/Article/sections/cmp.tex), Git blob `5c573a478a5b1863a3892a4e07cf2ef2df99fe09`.

The relevant inherited facts are the character identity in `spn:lem:alt-gram` and the alternating-rank enumeration in `spn:eq:alt-rank-count`. Their labels occur around lines 2702–2739. Averaging a bilinear character over an independent uniform vector pair gives the rank-dependent bias used in this paper. These are source ingredients, not novelty claims.

The hidden-form section, `spn:sec:hidden`, already contains critical recovery laws and a Gaussian window for a different block experiment. The question `spn:q:symplectic`, around lines 5914–5927, asks about noisy observations of blocks sharing an unknown source form. The present scalar model—with known random probes and independent additive noise of a known fixed law—is related to that question. No equivalence with the complete block experiment is established, and the paper does not claim to settle that larger problem.

The source comparison used targeted reading and text searches of the relevant finite-field and hidden-form material. It was not a verification of every theorem in the article.

## 2. Six incoming archives

The following archives were fetched at the same pinned commit from `Analysis/GeneralizedRiemannHypothesis/docs/incoming/`. Their Git blob identifiers identify the exact ZIP bytes.

| Archive | Git blob SHA | Subject and closest overlap |
|---|---|---|
| `symplectic_universality.zip` | `c4b936b47f3a853c2d10d1c671705fcc3fdc1d37` | Growing-radical symplectic compression laws. Its rank-dependent character calculation is a shared ingredient; its Gram perturbation is not independent observation noise. |
| `rank_query_rigidity.zip` | `a0a5b7ec09e260439912f1dd73981bcaff986043` | Rank-law ambiguity under moment constraints. It treats noiseless vector-valued adaptive queries and stability under errors in moments. |
| `rank_camouflage.zip` | `678f1ccf71d44ebf91c4299c0cad17e269d7e018` | Extremal positive-type constructions with matching off-diagonal compression rank laws. |
| `rank_profile_grh_2026-11-28.zip` | `a151cae968fefc085fda63e9a3f4d7c08363d24a` | Rank-profile Fourier bounds for block distributions and a conditional prime-generated application. |
| `grassmann_return_mixing.zip` | `763280e124921c8f2bca5163940c63b93fc0b45c` | Grassmann containment mixing and nullity laws from return probabilities. Gaussian-binomial terminology here does not describe channel dispersion. |
| `integral_gram_phases_2026-11-28.zip` | `6dab96d9545c1c1ae7d05104dfe1d4002cd41334` | Integral Gram determinant phases, prescribed zero minors, and rigidity. |

No matching noisy scalar-identification, capacity, Gaussian channel-dispersion, or third-order query theorem was located in these six archives.

Two terminology collisions required closer reading. In `symplectic_universality/paper.tex`, around line 194, the Fourier proof treats random Gram perturbations and restrictions of a degenerate form. In `rank_query_rigidity/paper.tex`, proposition `prop:adaptive` concerns queries $x\mapsto Mx$; theorem `thm:noisy` concerns errors in Gaussian-binomial moments. Neither statement establishes the observation model in the present paper.

### Exact inspection scope

Each archive was retrieved through `fetch_file` with `encoding=base64`, decoded, and its text members extracted. The review read all six main TeX abstracts or opening descriptions and section/theorem headings, searched the extracted TeX, Markdown, text, and bibliography files, and read relevant passages around hits. Search terms covered noise, capacity, entropy, channel, dispersion, Berry–Esseen, Shannon, normal approximation, decoding, puncturing, error probability, second/third order, adaptive queries, and rank-one measurements.

The bundled copy `integral_gram_phases/sources/proveit_spn.tex` was excluded from this pass because it repeats upstream source material. The archives' complete proofs, programs, and PDFs were not independently audited. **Only these six named incoming archives were checked; no comprehensive review of the incoming directory is claimed.** The accompanying `source_map.json` records their canonical URLs and SHA-256 hashes.

## 3. Primary-literature comparison

The papers below were inspected at the stated locations. They establish substantial parts of the background; their general techniques are not claimed as inventions of the present note.

| Primary source | Relevant prior result | Boundary of the comparison |
|---|---|---|
| [Randriambololona, 2015](https://arxiv.org/html/1501.05978v1), §§3–4 and Theorem 16 | Random rank-one spanning and the interpretation of product codes through bilinear evaluations. | The inspected result is noiseless; no matching noisy finite-blocklength theorem was located. |
| [Guruswami–Mosheiff, 2024](https://arxiv.org/html/2109.11725v5), Theorem 6 and §9 | Random puncturings of sufficiently low-bias mother codes attain capacity against additive memoryless noise. | The full alternating mother code has fixed rank-two bias $q^{-2}$. The theorem's stated small-bias requirement therefore does not directly give an arbitrary approach to capacity for this full family. |
| [Tan–Balzano–Draper, 2011](https://arxiv.org/html/1104.4302v4), §V-B, Corollaries 9–10 | Noisy low-rank recovery over finite fields under dense or sparse random sensing. | The sensing ensemble differs. The displayed noisy sufficient condition does not match its converse. |
| [Polyanskiy–Poor–Verdú, 2010](https://people.lids.mit.edu/yp/homepage/data/finite_block.pdf), abstract and introductory finite-blocklength discussion | Achievability, converse, and normal approximation expressed through channel capacity and dispersion. | These information-theoretic concepts are established background. The cited author-hosted file is a draft; the published DOI is [10.1109/TIT.2010.2043769](https://doi.org/10.1109/TIT.2010.2043769). |
| [Tomamichel–Tan, 2013](https://arxiv.org/abs/1212.3689v3), author abstract and publication record | A one-half-log-blocklength third-order upper correction under positive dispersion. | This is an established coding correction, not an achievement result for the restricted pairing ensemble. |
| [Twitto–Sason–Shamai, 2006](https://ece.technion.ac.il/wp-content/uploads/2021/01/publication_574-1.pdf), modified Shulman–Feder discussion, PDF pages 7–9 | Partitioning codewords and combining union bounds with bounds on the remaining bulk. | Separating exceptional codewords from a random-like bulk is an established method. |
| [Liu–Effros, 2020](https://arxiv.org/html/2005.06428v1), Theorems 10 and 15, Remark 14 | Dependent-ensemble RCU bounds and LDPC normal approximation with a spectrum-ratio penalty. | These general bounds do not supply the pairing ensemble's rank estimates; applying this approach still requires controlling its exceptional low-rank sector. |

The full-text literature search additionally used the names random puncturings of order-two Reed–Muller evaluation subcodes, Grassmann and Plücker codes, learning quadratic forms from noisy samples, rank-one random linear codes, matrix sensing, weight-spectrum bounds, and finite-blocklength dispersion. This was a targeted search rather than an exhaustive bibliographic survey.

## 4. Cautious novelty framing

The ensemble-specific assertion is that the full alternating-form pairing family, retaining its low-rank differences, attains the established capacity, dispersion, and logarithmic coding terms. The general normal approximation, the logarithmic coefficient, random-coding likelihood bounds, and the strategy of treating exceptional codewords separately are not new claims.

The rank-two bias explains why a theorem requiring globally vanishing mother-code bias does not apply directly. The paper's additional work is the rank-specific estimate that makes the exceptional sector negligible while preserving the full message family. No matching statement was found in the bounded comparison above. That does not rule out an unlocated theorem, an immediate reformulation known to specialists, or unpublished prior work.

The paper does not claim efficient decoding, adversarial-noise capacity, a solution of the source's complete noisy-block question, or publication priority. Its mathematical arguments are supplied in the paper and finite computations serve as checks of particular cases.

## 5. Proof and provenance boundary

The present theorem is based on elementary finite-field and probability arguments and does not assume RH or GRH. No fresh compilation of the repository's Lean development, comprehensive audit of its RH/GRH proof, or new Lean formalization is claimed. This source record distinguishes the repository's motivating statements from the particular inputs rederived in the accompanying paper.
