# Two sharp threshold results developed from ProveIt

Prepared November 28, 2026.

This package contains two mathematical research notes with complete human-readable proofs, their LaTeX sources and PDFs, and reproducible finite checks. Both main theorems are unconditional. One application in the Fourier-sampling note uses Dirichlet GRH as stated in the source repository.

The source snapshot is `VladimirReshetnikov/ProveIt` at commit
`22cb158b557d0da140ca73059e58aeb3e887f832`.

## 1. An exact Poisson law for binary orthogonal principal kernels

Read `orthogonal_poisson/orthogonal_poisson.pdf` or build
`orthogonal_poisson/orthogonal_poisson.tex`.

Let Q be uniformly distributed among binary n-by-n orthogonal matrices. Let Z count unordered complementary pairs of coordinate subsets for which the corresponding principal submatrix has nullity at least r. With n = r² + t, where t is any fixed integer, the note proves

    Z  →  Poisson(2^(t−1) / γ),     γ = ∏_{j≥1}(1−2^(−j)).

The maximum principal nullity is consequently r or r−1, with limiting probabilities 1−exp(−2^(t−1)/γ) and exp(−2^(t−1)/γ). At a perfect square the first probability is approximately 0.8229588893.

This resolves the critical-window portion of the explicit question `spn:q:binary` in `Article/sections/cmp.tex`. The separate fixed-gap product question in the same source paragraph is not addressed. The paper also proves exact translations to matched-erasure ambiguity in an orthogonal graph code and minimum entanglement across matched balanced cuts of its uniform code state.

The proof includes the needed one- and two-support estimates. Its new step is a uniform factorization across clusters, with an explicit treatment of the fixed all-ones vector in characteristic two. The subsequent factorial-moment argument controls the aggregate contribution of every clustered tuple.

## 2. Sharp tail thresholds for Fourier sampling at prime logarithms

Read `prime_sampling/prime_sampling.pdf` or build
`prime_sampling/prime_sampling.tex`.

Let A = π/2 and let ν be a finite complex measure on the real line. Assume

    ∫ exp(A|u| − C|u| / log(e+|u|)^k) d|ν|(u) < ∞.

For every k > 1 and C > 0, the values of the Fourier transform of ν at log p, even using only primes in one fixed reduced arithmetic progression, determine ν uniquely. For 0 < k ≤ 1 the conclusion fails for every C > 0. The counterexamples can be smooth, everywhere positive, even probability densities; can agree at every positive and negative prime-power logarithm; and can share any prescribed finite initial block of ordinary moments.

For the finer discount C|u|/(log|u| log log|u|), with regularized logarithms specified in the paper, uniqueness holds for C < π/2 and counterexamples exist for C > π/2. The equality case C = π/2 is left open.

This classifies a substantial family of weights in the critical-weight question at the end of `Article/sections/chz.tex`. It extends the repository's polynomial-discount endpoint result. Under the repository's Dirichlet GRH input, the same thresholds govern identifiability of finite mixtures of translated or blurred primitive Dirichlet zero measures. The unconditional Fourier theorem does not require that input.

## Contents and reproduction

- Each paper directory contains its `.tex`, compiled `.pdf`, a finite-check program, and the corresponding results.
- `SOURCE_MAP.md` gives the repository inputs, scope of the new claims, and dependency distinctions.
- `VERIFICATION.md` records proof review, finite checks, PDF checks, and the limits of those checks.
- `provenance/` identifies the inspected snapshot and contains a scoped literature-search report.
- `build.sh` recompiles both PDFs with a normal TeX Live installation.
- `SHA256SUMS` records the final deliverable hashes.

To build the PDFs, install a normal TeX Live distribution including latexmk, Latin Modern, amsmath, amsthm, mathtools, geometry, microtype, enumitem, booktabs, xurl and hyperref, then run:

```sh
bash build.sh
```

The check programs state their Python dependencies and usage in their headers. Their recorded outputs are included so the mathematics can be read without executing code.

To reproduce the checks from the package root, use Python 3.10 or later, with `mpmath==1.3.0` for the analytic checks:

```sh
python3 orthogonal_poisson/verify.py --output orthogonal_poisson/verification_results.json
python3 prime_sampling/checks/prime_sampling_checks.py --output prime_sampling/checks/prime_sampling_checks.json
```

The matrix checks use only the Python standard library. Rerunning them changes the recorded elapsed time. Rebuilding a PDF may also change its metadata, so a rebuild is not expected to preserve the distributed file hashes.

## Verification and novelty status

The proofs were developed and reviewed by separate assistant workstreams, with a further review of the final manuscripts. This is not external peer review. The finite calculations check identities, normalizations, and selected analytic constructions; they are not proofs of the limiting theorems.

No Lean formalization of either new result is included or claimed. The repository's Lean RH/GRH development was inspected through its documentation, not independently rebuilt here.

The relevant source sections, a keyword scan of the consolidated article and newer incoming reports, and targeted external searches did not reveal these exact threshold statements. This is a scoped novelty assessment, not certification of global priority. The papers distinguish their new arguments from established inputs and identify the endpoint and quantitative questions they leave open.
