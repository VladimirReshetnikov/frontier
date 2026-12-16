# How much can a few translates span?

Read **translate_selection.pdf** for the full proofs. The first six pages derive a sharp translate-selection law from the moment estimates in the Dirichlet GRH development. The next three pages use coordinate subspaces to study cyclic coverings and prove a coefficient-two lower bound for covering multiplicity.

## Rebuild the paper

Keep both TeX files in one directory, then run the following commands with a standard TeX Live installation.

```sh
pdflatex -interaction=nonstopmode -halt-on-error translate_selection.tex
pdflatex -interaction=nonstopmode -halt-on-error translate_selection.tex
```

The bibliography is embedded. The PDF includes links to the pinned sources and published papers. **source_map.md** identifies the exact Lean declarations used in the application.

## Reproduce the finite checks

Use Python 3 with SymPy installed for the rank calculations. The variance checks use only the Python standard library. The output files in this archive record the supplied scripts' results.

```sh
python check_rank.py
python check_variance.py
```

The rank script checks a noncommuting group orbit and a seven-translate incidence construction in exact arithmetic. The variance script checks the sharp variance and gap, the inequalities for overlaps and selected Bernoulli lower tails. The limiting statements and the bound for all sufficiently large set sizes are established by the analytic proofs in the paper.

The source theorem and arithmetic scale data are pinned to ProveIt revision `5de4aafaf8fc5d50e4050a970dee52284c41c8ba`. References to the covering-multiplicity problem use the numbering in arXiv:0910.3815v2. The new results are written proofs and have no accompanying Lean formalization.
