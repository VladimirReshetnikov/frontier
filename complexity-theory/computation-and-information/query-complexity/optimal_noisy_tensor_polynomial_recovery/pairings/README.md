# Study 307 · Alternating pairings and finite graph certificates

[Full paper](../paper.pdf) · [TeX](../paper.tex) · [Guide](../README.md)

Section 8 gives the rank-dependent likelihood and packing bounds behind the graph certificates here. Sections 2–6 give the general theorems, normal approximation and proof.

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

## Files

| Path | Purpose |
|---|---|
| `../paper.pdf` | Complete compiled paper, including proofs and references |
| `../paper.tex` | Editable LaTeX source |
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

Use Python 3.10 or later from this directory.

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

Follow the [build instructions](../README.txt) from the parent directory. The supplied figure PDF is sufficient for rebuilding. The [checksums](SHA256SUMS) cover the supporting files in this subtree. Regenerated outputs can vary in timestamps and metadata.
