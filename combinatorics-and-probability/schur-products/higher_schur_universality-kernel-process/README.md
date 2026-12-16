# Universal critical laws for polynomial sampling and random code powers

Start with **paper.pdf**. The full editable source is **paper.tex** and the files in **sections/**.

## Result

For every fixed finite field F_q and every fixed power d >= 2, random code powers have the same limiting dimension law as iid random matrices, including the exact constant-offset transition. The result uses the true dimension of homogeneous polynomial functions after Frobenius identities are removed. It also proves total-variation universality of whole polynomial relation spaces and the subsequent kernel process, with a universal interpolation-overhead law and convergence of all fixed moments.

The general theorem covers sufficiently large subspaces of all reduced polynomials of bounded degree, including binary affine Reed-Muller spaces. The proof uses an extension of the supplied repository's relation-space method and the external Moshkovitz-Zhu partition-rank theorem. RH and GRH are not assumptions.

## Scope and research status

The paper contains a complete human-readable derivation relative to the stated published partition-rank input. Two separate AI-assisted proof-review passes found no remaining mathematical gap; this is additional scrutiny, not independent journal refereeing. The precise result was not located in a targeted prior-art search and extends the inspected ProveIt snapshot, but worldwide priority is not certified. It gives the fixed-field, fixed-degree asymptotic branch of Randriambololona's Problem 23, not exact finite-size probabilities or a result for growing degree.

No Lean proof or Lean build is claimed. `formalization/PLAN.md` distinguishes the formalization tasks from completed work. Exact computation is evidence about the finite identities and examples, not a proof of the asymptotic theorem.

## Reproduce

```bash
python3 code/exact_checks.py --output-dir evidence
python3 code/limit_laws.py
python3 code/build.py
```

The exact checks need Python 3.10+ and no third-party packages. Limit-law tables also use only the standard library; add `--no-figure` to avoid Matplotlib. The supplied PDF/PNG figure makes the LaTeX build independent of plotting dependencies.

The document requires a normal pdfLaTeX installation with standard packages, including Latin Modern, AMS packages, microtype, geometry, booktabs, and hyperref. `code/build.py` runs three passes and has a private-format fallback for an installed Debian TeX distribution missing its generated format. Normal installations can simply run `pdflatex paper.tex` twice.

## Files

- `paper.pdf`, `paper.tex`, `sections/`: complete argument and references.
- `code/exact_checks.py`: exact Gaussian inversion, iid matrix, Frobenius quotient, and finite subspace calculations.
- `code/limit_laws.py`: rational enclosures, dimension tables, and the figure.
- `code/build.py`: PDF build helper.
- `evidence/exact_checks.json`: executed exact checks and finite examples.
- `evidence/limit_laws.json`, `critical_window.csv`: limiting probabilities and moment enclosures.
- `evidence/source_manifest.json`: exact repository commit, source paths, and reviewed literature.
- `evidence/verification_and_scope.md`: proof-review conclusions and limitations.
- `evidence/build_summary.json`: final build status.
- `figures/critical_window.pdf`, `.png`: computed limiting laws.
- `formalization/PLAN.md`: unimplemented formalization map.
- `SHA256SUMS`: checksums for all deliverable files except the checksum manifest itself.

The repository snapshot is `1cc12846e422a552c874341eb0f718f426535be2`. No remote repository files were changed.
