# Random polynomial constraints at the interpolation threshold

**Research manuscript dated 28 November 2026.**

The proposed main result is complete-kernel universality for evaluations of
fixed-degree reduced polynomial functions over every fixed finite field.
At `N = D + u` independent random evaluation points, the law of the entire
coefficient kernel approaches the law of a uniform random matrix kernel in
total variation. The theorem is uniform over coefficient subspaces of
dimension at least `delta * m^d`, and includes a stretched-exponential rate.

The main applications are the exact critical-window defect distribution for
every fixed Schur power of random linear codes, a maximum-rank profile
uniform in all code lengths, and the complete erasure-ambiguity law for
high-rate Reed–Muller codes within a fixed offset of their redundancy.

## Start here

- `paper.pdf`: compiled research manuscript, with all proofs and references.
- `paper.tex`, `sections/*.tex`, `references.bib`: complete editable source.
- `checks/verify.py`: exact finite checks and reproducible numerical illustrations.
- `checks/results.json`: full recorded verification and simulation results.
- `checks/verification_summary.md`: readable account of the checks and their limits.
- `checks/exact_results.json`: separate rerun of exact checks from this delivered copy.
- `checks/plot_laws.py`, `figures/limiting_laws.pdf`, `figures/limiting_laws.png`:
  reproducible plots of exact limiting formulas; these are not empirical data.
- `audit/`: source provenance, mathematical review notes, and bounded novelty audit.
- `formalization_plan.md`: a proposed Lean development plan, not a formal proof.
- `SHA256SUMS`: checksums of the included artifacts, excluding this manifest itself.

## Build and reproduce

On a usual TeX Live or MiKTeX installation with `latexmk`, run:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error paper.tex
```

The manuscript uses common LaTeX packages: AMS math, Latin Modern, geometry,
booktabs, microtype, graphicx, enumitem, hyperref, cleveref, and fancyhdr.

Run all exact finite checks with Python 3 (standard library only):

```sh
python3 checks/verify.py --quick --output checks/exact_results.json
```

Reproduce the full recorded experiment, including the larger binary-cubic
simulations:

```sh
python3 checks/verify.py --output checks/results.json
```

The full run took about 67 seconds on the original execution environment;
timing will vary. Seeds are fixed in the script. It reports nullity counts,
confidence intervals, and duplicate-point diagnostics. Finite experiments
do not prove the asymptotic theorem or validate the external rank theorem.

Regenerate the figure (requires Matplotlib):

```sh
python3 checks/plot_laws.py
```

Check archive contents after extracting with any SHA-256 utility; on systems
with GNU coreutils:

```sh
sha256sum -c SHA256SUMS
```

## Attribution and status

The research starts from the Fourier/subspace-inversion approach in
Vladimir Reshetnikov's ProveIt repository, pinned to commit
`f35a6fac9d9d96f4bf929dbf7569bc0c8dd96278`. That source already contains
complete relation-space universality and its quadratic/Schur-square
application. Those ingredients are credited, not claimed as new.

The deep published input is the polynomial analytic-rank/partition-rank
bound of Milićević and Janzer. The uniform-matrix defect law is classical.
The proposed extension is the all-degree, all-finite-field evaluation-kernel
theorem, proved using a nonvanishing criterion and recovery of squarefree
coefficients through a trace tensor, together with the stated consequences.

This archive contains a complete mathematical argument and supporting exact
checks. It does not contain a Lean proof, independent human peer review, or
a certificate of publication priority. Automated mathematical reviews found
no unresolved gap under the stated hypotheses. The bounded source search
did not locate the exact theorem; originality remains subject to further
expert literature review. The result is independent of RH and GRH.

Fixed field, fixed degree, and the coefficient-dimension lower bound are
essential stated hypotheses. The paper does not establish a growing-degree
extension, practical numerical convergence constants, a new decoder, or a
cryptographic security guarantee.
