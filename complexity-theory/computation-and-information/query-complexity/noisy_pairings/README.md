# Noise-optimal recovery from random pairings

Prepared for Vladimir Reshetnikov — November 28, 2026.

Start with **paper.pdf**. The complete editable mathematical source is **paper.tex**. This package contains a research theorem and proof, exact finite arithmetic verification, certified finite measurement brackets, a numerical figure, and the source/novelty comparison used to delimit the claim.

## Main result

An arbitrary alternating n by n matrix H over a fixed finite field F_q has D=n(n−1)/2 independent entries. Observe known independent uniform vector pairs through

    Y_i = u_i^T H v_i + Z_i,

where the Z_i are independent with a known fixed law nu. Set

    C = 1 − H_q(nu),
    V = Var[log_q(q nu(Z))].

For C>0, V>0, and any fixed error target epsilon in (0,1), the optimal number of observations is

    D/C + sqrt(D V/C^3) Phi^(-1)(1−epsilon)
        − log_q(D)/(2C) + O(1).

This expansion holds both for nonadaptive bilinear designs with a success guarantee for every H and for the larger class of arbitrary adaptive field-valued observations with only average success required. The length must be fixed. The achievable scheme uses maximum-likelihood decoding; computational efficiency is not claimed.

The proof also gives an explicit finite-size inequality, a normal approximation with error O(N^(-1/2)), concentration over random designs, a finite adaptive packing converse, and extensions to nonsingular alternating forms, symmetric bilinear forms, and sufficiently balanced rectangular matrices. Noise with zero information variance is treated separately.

## Concrete certified consequence

Over F_2 the unknown alternating matrix is the adjacency matrix of an arbitrary simple labeled graph. A probe is the parity u^T H v of a known pair of vertex subsets; overlaps are allowed and the matrix formula determines the count. Suppose each answer is independently flipped with probability 1/10.

For at least 90% exact recovery, the following intervals are certified by integer arithmetic:

| Number of vertices | Unknown edge bits | Necessary number of queries | Sufficient number of queries |
|---:|---:|---:|---:|
| 50 | 1,225 | 2,406 | 2,411 |
| 100 | 4,950 | 9,532 | 9,536 |

The necessary endpoint covers every fixed-length adaptive query scheme under a uniform graph prior. The sufficient endpoint proves existence of a deterministic bilinear design whose maximum-likelihood decoder reaches the target for every graph. It does not identify that design explicitly.

`code/certify_endpoints.py` uses exact integers throughout. Its four decisive inequalities and outward-rounded decimal intervals are recorded in `evidence/endpoints_exact.json`. Hashes of the large numerator, denominator, and cross-multiplication margin are included so the exact calculation can be reproduced without embedding hundreds of thousands of digits.

## Relationship to ProveIt and status of novelty

The motivating source is the rank-dependent Fourier and hidden-form analysis in `Analysis/GeneralizedRiemannHypothesis/Article/sections/cmp.tex`, pinned to commit `1cc12846e422a552c874341eb0f718f426535be2`. The proof turns its low-rank/high-rank separation into a likelihood-decoding argument. Every finite-field lemma required for the new theorem is proved in the paper. No RH or GRH assertion is a hypothesis.

The proposed contribution is attainment of the capacity, Gaussian, and logarithmic terms by this specific full bilinear measurement ensemble, including its persistent low-rank competitors. Those information-theoretic terms, the use of likelihood bounds, and exceptional-codeword partitions have established precedents. A targeted primary-literature comparison and inspection of the main article and six relevant incoming archives did not locate the same ensemble theorem. This is not a certification of publication priority or breakthrough status. See `evidence/source_comparison.md` and `evidence/source_map.json` for the exact scope and identifiers.

This is an AI-assisted mathematical research note with an internal proof-review pass. It is not externally peer reviewed and does not include a Lean formalization. The exact arithmetic checks support the finite identities and numeric consequences; the general theorem rests on the written proof.

## Files

| Path | Purpose |
|---|---|
| `paper.pdf` | Complete compiled paper, including proofs and references |
| `paper.tex` | Editable LaTeX source |
| `code/verify_exact.py` | Standard-library verification over F_2, F_3, and F_4 |
| `code/certify_endpoints.py` | Exact integer certificates for the four finite endpoints |
| `code/finite_bounds.py` | Independent standard-library finite-bound evaluations |
| `code/finite_blocklength.py` | Numerical data and publication figure generation |
| `code/README.md` | Mathematical and implementation details of the checks |
| `data/finite_blocklength.csv`, `.json` | Data behind the figure |
| `figures/finite_blocklength.pdf`, `.png` | Vector and raster versions of the figure |
| `evidence/exact_validation.json` | Exhaustive finite arithmetic results |
| `evidence/endpoints_exact.json` | Exact finite measurement certificates |
| `evidence/finite_bounds.csv`, `.json` | Independent floating-point numerical evaluations |
| `evidence/math_review.md` | Scope and findings of the separate internal proof review |
| `evidence/source_comparison.md`, `source_map.json` | Source dependencies, overlap check, and literature comparison |
| `evidence/build_validation.json` | Build and verification record |
| `requirements-figure.txt` | Versions used to regenerate the numerical figure |
| `SHA256SUMS` | Checksums of the delivered files |

## Reproduce the exact checks

From the extracted package directory, with Python 3.10 or later:

```sh
python3 code/verify_exact.py
python3 code/certify_endpoints.py
python3 code/finite_bounds.py
```

These three programs use only the Python standard library. The first two are exact arithmetic; the third evaluates rigorous formulas in floating point and labels that distinction in its output. The default output files are inside `evidence/`.

## Regenerate the figure and data

The supplied figure was generated with Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, and Matplotlib 3.10.8. In an environment with these libraries:

```sh
python3 code/finite_blocklength.py
```

Alternatively, install the listed versions in an isolated Python environment using `requirements-figure.txt`. The program writes the CSV/JSON data and both figure formats. The plotted bounds are floating-point evaluations, not interval certificates; the four integer-certified endpoints are supplied separately.

The figure shows analytic finite bounds, not an empirical decoding simulation. Its normal-approximation curve includes the logarithmic correction but leaves the unknown bounded centering term at zero. Use the finite inequalities or the exact endpoint certificates when a guaranteed finite count is needed.

## Rebuild the paper

With a normal TeX Live installation containing the packages named in `paper.tex`, run:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error paper.tex
```

If latexmk is unavailable, run `pdflatex -interaction=nonstopmode -halt-on-error paper.tex` twice. The figure PDF is already supplied, so rebuilding the paper does not require rerunning Python or fetching remote assets.

Regenerating verification reports may change their runtime fields, and rebuilding the PDF may change timestamps. The checksums describe the delivered versions. They are not intended to promise bit-identical PDF output across TeX installations.

## Scope boundaries

The observations and the noise law are known, noise samples are independent, and the observation count is fixed. The result gives information-theoretic recovery, with potentially exponential decoding cost. It does not prove efficient decoding, adversarial-error correction, a variable-stopping-time bound, the entire noisy symplectic-block experiment posed in the repository, or a theorem about higher-order tensors. The paper states these limits explicitly.
