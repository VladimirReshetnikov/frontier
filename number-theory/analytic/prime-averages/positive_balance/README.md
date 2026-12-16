# Sharp sparse balancing of prime-counting errors

Research note based on the ProveIt development, November 28, 2026.

Start with **positive_balance.pdf**. The complete editable source is
**positive_balance.tex** together with the included section files.

## Main result

Fix any finite list of d reduced residue classes (different moduli are
allowed). Write

    E_(q,a)(x) = [psi(x;q,a) - x/phi(q)] / sqrt(x),

where psi counts prime powers with von Mangoldt weights. Let beta_(q,a)
be twice the character-weighted multiplicity of zeros at s=1/2, as defined
precisely in the report.

Taking Dirichlet GRH for the relevant characters as an input, there are
constants C0 > 1, A > 0, and X0 such that every X >= X0 admits at most d+1
integer cutoffs in [X,C0 X] and a single set of positive weights summing to
one for which every corrected weighted error has absolute value at most

    A (1 + log X) / sqrt(X).

The cutoffs and weights are shared by all d observables. There is no
assumption of simple zeros, central nonvanishing, or independence of zero
ordinates. C0 depends on the fixed list and is not given a small numerical
bound. The theorem is not uniform for moduli growing with X.

The order log(X)/sqrt(X) is best possible for arbitrary fixed lists in a
fixed multiplicative window, even allowing any number of positively
weighted points. The explicit obstruction is the difference between all
prime powers and odd prime powers, namely the powers of two.

## General analytic result

For a measurable vector f on [0,infinity) with polynomial growth, assume
its coordinate Laplace transforms extend holomorphically to a disk of
radius R about zero. For large T and 2/R <= H <= T/2, a common positive rule
with at most d+1 nodes in [T-H,T+H] has error at most

    K0 (1+T)^(k+1) exp(-R H/8).

An explicit K0 and a complete Gaussian-contour proof are supplied. In
particular H = O(log T) gives any desired inverse-power accuracy. An
independent proof using positive powers of sinc is included in Appendix A.
This general result does not use RH or GRH.

## Rebuild and reproduce

Use a conventional TeX Live installation containing the packages named
in the master file (amsmath, amsthm, mathtools, lmodern, microtype, geometry,
booktabs, tabularx, enumitem, graphicx, xcolor, fancyhdr, and hyperref).
From this directory:

```sh
latexmk -pdf positive_balance.tex
```

Alternatively run `pdflatex positive_balance.tex` three times to settle
the contents and cross-references. The included figure PDF is sufficient
to rebuild the report; regenerating the numerical illustration is optional.

The finite prime example has an independent verifier using only Python's
standard library:

```sh
python3 code/verify_prime_certificate.py
```

It regenerates `data/prime_certificate.json` from an integer prime sieve,
rational weights, outward-rounded logarithm series, and integer square
roots. It certifies absolute residuals below 10^-13 for the three classes
(3,1), (3,2), and (4,1), with cutoffs

    247428, 249270, 250594, 254609

and weights

    (258363580825, 267885239466, 238695334307, 235055845402) / 10^12.

The central corrections for these classes are zero; the report proves
this directly. The verifier checks this finite arithmetic instance, not
the asymptotic theorem and not GRH.

The exploratory illustration requires NumPy, SciPy, and Matplotlib:

```sh
python3 code/numerical_demo.py
```

It regenerates `data/numerical_demo.json` and
`figures/positive_balance_demo.pdf`. This program uses floating-point
linear programming to illustrate positive compression. Small displayed
floating-point residuals are not used as exact certificates. Versions of
its dependencies are recorded in the JSON output. Different linear-program
solvers or versions may find different equally valid rules.

To repeat the source-provenance audit, supply an existing ProveIt checkout
at commit `ce67454d4cffeda1deda91a351761ebf1b902655`:

```sh
python3 code/audit_source.py /path/to/ProveIt
```

This is read-only. It records pinned Git object identifiers, SHA-256
hashes, toolchain declarations, and relevant declaration locations.
It does not compile or validate any Lean theorem.

## Files

| Path | Purpose |
| --- | --- |
| `positive_balance.pdf` | Complete mathematical report |
| `positive_balance.tex` | Master LaTeX source and bibliography |
| `sections_*.tex` | Main theorems, complete proofs, source comparison |
| `appendix_sinc.tex` | Independent positive sinc-power argument |
| `appendix_reproduction.tex` | Reproduction instructions and finite example |
| `figures/positive_balance_demo.pdf` | Vector figure used by the report |
| `code/verify_prime_certificate.py` | Integer-arithmetic finite verifier |
| `data/prime_certificate.json` | Exact outward bounds for the prime example |
| `code/numerical_demo.py` | Numerical illustration and positive compression |
| `data/numerical_demo.json` | Numerical results and environment versions |
| `code/audit_source.py` | Read-only source-provenance script |
| `evidence/source_audit.json` | Pinned source identities and declaration locations |
| `evidence/build_check.json` | Build, reference, rendering, and certificate checks |
| `notes/verification.md` | Evidence, scope, and limitations |
| `notes/formalization.md` | Concrete plan for a future Lean formalization |
| `SHA256SUMS` | Integrity hashes for the deliverable files |

## Sources and scope

The starting idea is `New.HasAnalyticLaplaceGerm` and the favorable-cutoff
lemma in `src/Lib/Analytic/SignedLaplaceCutoff.lean`, together with the
prime-remainder application in `src/New/Reduction/Zeros/PrimeCutoff.lean`.
The prime result takes the Dirichlet-GRH conclusion stated by
`LFunction_eq_zero_re` in the pinned repository as input. All source URLs
and classical analytic references are in the report and source audit.

The mathematical arguments in this note were derived and independently
reviewed during this task. The new theorems were not formalized in Lean,
and the full upstream GRH development was not rebuilt here. A targeted
comparison found no identical combined theorem in the inspected sources;
publication priority has not been established. Positive quadrature,
Laplace localization, almost-periodic mean properties, and the prime
explicit formula are classical ingredients and are credited accordingly.
