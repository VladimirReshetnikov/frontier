# Source manifest

Inspected for this research continuation on 14 December 2026.

## Repository snapshot

Repository: https://github.com/VladimirReshetnikov/ProveIt

Commit: `734ca6d57353663146439e54b2dacb56b54c7079`

Requested source:

- Path: `Analysis/FabiusFunction/docs/semi-formalized-research-frontiers/drafts/rvachev_up_fourier_decay/Rvachev_Up_Fourier_Decay-2/Rvachev_Up_Fourier_Decay-2.tex`
- Git blob: `614f8b39d9c73a9f54d987dfb7ccda2ec055fffd`
- The requested directory was reviewed for its Fourier-decay framework. This paper does not claim to audit every result in that long draft.

Related source inspected to distinguish inherited results from new extensions:

- Path: `Analysis/FabiusFunction/docs/semi-formalized-research-frontiers/drafts/exponents-and-q-series/geometric_q_fabius_frontiers/geometric_q_fabius_frontiers.tex`
- Git blob: `3ea0c02729f18cf45bf5e97a5e5ba8720092949b`
- Part VI contains exact derivative norms, the spectral/lognormal moment bridge, and the explicit spectral-null-modes conjecture. Those earlier results are attributed in the new paper.

The requested `docs/theorems/web` catalog was inspected as a source index. The new proofs do not assume unverified claims from that catalog.

## Input digests

The following SHA-256 digests identify the actual local copies used. These inputs are not duplicated in the output archive.

| Input | Local input filename | SHA-256 |
|---|---|---|
| Attached asymptotics archive | `fabius_asymptotics(3).zip` | `33465525b86292d71dda654aea7365b9c2a406df0b12d06678e90467053dcb53` |
| Attached exact-values archive | `fabius_exact(3).zip` | `4fffac9e338f117340a0c4c0d47e0dbd4127ddb0ac1f46c54fab0c9eb8adebe0` |
| Attached inverse archive | `fabius_inverse(3).zip` | `02bb63dcc92e5643df0f3c1956afea5962bc463a62117655e609316acf353a85` |
| Requested Fourier draft, TeX | `fourier_draft.tex` | `25481c971ad8dff6093d391b8367cb009ae068a8db22c6ef06a6d790b8f055de` |
| Related geometric frontier volume, TeX | `geometric_frontiers.tex` | `36c3fc390a4ea30a7abae97a3ea9b9c8eb29da49046b78dc5bfc54c21f516cb3` |
| Attached asymptotics paper, TeX | `fabius_asymptotics.tex` | `22febd4b08776f7f992de45aa05dd75a8a30e0acfe0c35e0c46619419c48493a` |
| Attached exact-values paper, TeX | `fabius_exact.tex` | `eca595930da02399dc5d69a381e2eddce067d77cda0adcf2c864240d79c49866` |
| Attached inverse paper, TeX | `fabius_inverse.tex` | `84c824afaa245044b69d7ef5f5a4123c61e2ca3f92fc797dc4ddd02d83811b2f` |

## Primary literature compared

The paper's bibliography supplies the full citations and describes their roles.

- Arias de Reyna, *An Infinitely Differentiable Function with Compact Support: Definition and Properties*: https://arxiv.org/abs/1702.05442
- Baake and Grimm, *The Singular Continuous Diffraction Measure of the Thue–Morse Chain*: https://arxiv.org/abs/0809.0580
- Nicol and Török, *A Note on Large Deviations for Unbounded Observables*: https://arxiv.org/abs/1904.02227
- Nicol and Schindler, *Large Deviations for Observables with Logarithmic Singularity and Differentiability of the Pressure Function*, arXiv:2610.35221v1, dated 26 October 2026 in the inspected PDF copy: https://borowiecki.dev/pdf/2610.35221
- Defaveri and Smith, *Dynamical Phase Transition for a Logarithm Observable in Chaotic Systems*, arXiv:2610.21288v1, dated 15 October 2026 in the inspected PDF copy: https://borowiecki.dev/pdf/2610.21288
- Loughlin and Cohen, *Characteristic Function and Operator Approach to M-Indeterminate Probability Densities*: https://arxiv.org/abs/2203.11310 ; https://doi.org/10.1016/j.jmaa.2023.126999

The two 2026 manuscripts were read through the linked PDF copies. Their identifiers and dates are those printed in the documents. Novelty statements are relative to this inspected material, not an exhaustive claim of priority.

## Reproduction environment

- Python 3.12.16
- NumPy 2.3.5
- SciPy 1.17.0
- Matplotlib 3.10.8
- mpmath 1.3.0
- PDF compiled with Tectonic/XeTeX using the supplied complete TeX source and vector figures.

All limiting statements are supported by analytic proofs in the paper. Exact finite checks, floating-point quadrature, and plotted illustrations are explicitly separated.
