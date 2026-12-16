# M26: universal Diophantine solvability

Research note, 2026-11-29. Read `m26_diophantine.pdf` or compile the self-contained TeX source with `pdflatex` (twice, or use latexmk). All variables take values in N = {0,1,...}. Ordinary integer polynomial equality is encoded in arithmetic by moving negative terms to the other side.

## What the artifact establishes

`Q(t,z)=0` has a natural witness z iff the literal M26 table marks (11, read 0) at pre-transition time t. `P(n,t,z,s)=Q(t,z)+(t-n-s)^2` is universally solvable in n iff M26 marks infinitely often. The paper gives an internal arithmetic argument over classical IΣ1, using the cited ProveIt all-model exponentiation theorem; it also proves a true-Pi1 obstruction conditional on M26's published domination theorem. Independence and truth use M26's published theorems. This is a written proof, not a new kernel-checked Lean proof. The upstream Lean sources were read via GitHub; neither upstream project nor a combined Lean endpoint was rebuilt here.

## Literal data

* `polynomial.json`: variable names are ordered; indices are zero based. A residual's `terms` is a list of `[coefficient, monomial]`, where a monomial is a list of variable indices, repeated for powers, and `[]` represents 1. Q is the sum of squares of the first 2044 residuals, using indices 0 through 2858; t is index 0. P is the sum of squares of all 2045 residuals, using indices 0 through 2860; n is index 2859 and cutoff_slack is index 2860. To specialize P, fix n; all other variables are existential. For Q, fix t.
* `expanded_P.json`: literal sparse coefficient list for the ordinary quartic P (12,098 nonzero monomials). Q is obtained by omitting the final squared cutoff residual, i.e. subtracting `(t-n-cutoff_slack)^2` and dropping the last two coordinates. There are no exponentiation operators with variable exponents in either JSON file; repeated indices are only fixed-degree multiplication.
* `construct.py`: deterministic syntax generator, using SymPy for finite coefficient bookkeeping. It does not simulate the unbounded run or search for solutions. Each power call is replaced by the explicit positive-index Pell criterion in the report. No calls to an MRDP oracle or a network service.
* `verify.py`: verifies the table blob hash, run and packed equations, corrupted trace rejection, small subset and Pell leaf samples, and expanded polynomial evaluations. `checks.txt` records its output. It does NOT construct full roots of Q or P at actual event times (these witnesses are impractically large with the present subset encoding). The correctness theorem is established by the written proof, not empirical tests.

## Reproduce

```sh
python -m pip install sympy
python construct.py
python verify.py
pdflatex -interaction=nonstopmode -halt-on-error m26_diophantine.tex
pdflatex -interaction=nonstopmode -halt-on-error m26_diophantine.tex
sha256sum -c SHA256SUMS  # use on delivered bytes before regenerating PDF
```

## Provenance

Source links are in the report bibliography. The exact machine.tm bytes were obtained via the GitHub connector; Git blob SHA-1 `0da4ce4b56b7a861495dcdd82f88b984dc41ed26` (313 bytes). The upstream proof and internal arithmetic files were inspected at these blob hashes:

| Repository | File | Git blob SHA-1 |
|---|---|---|
| Mira-Cult/math | M26/README.md | b68ab69dc51eba90315d661648f3d5ab154d92f0 |
| Mira-Cult/math | M26/PROOF.md | 20f6a81a209427be55d8fa2125017678a178cfaf |
| Mira-Cult/math | BeeperPA/Stair26/PublicTable.lean | 03335ed35edcbd741847467f6af7bc2536038c3f |
| Mira-Cult/math | BeeperPA/MarkedPA.lean | 12fd6220b69466df5199265d782e87e57d5833e7 |
| Mira-Cult/math | BeeperPA/PATrace.lean | e959bb01058c5f5e25df94646312ac6f71b47f25 |
| VladimirReshetnikov/ProveIt | PellRepresentation.lean | 3f0960ffd88fb1a6805ffcb7d8608cb6198f5017 |
| VladimirReshetnikov/ProveIt | PowerRepresentation.lean | 19b2e720c2b7226263bbe9da67f7a3489c71f239 |
| VladimirReshetnikov/ProveIt | ModelRepPell.lean | 30c57a89c3ef490c95698899389ab64f746a1dae |
| VladimirReshetnikov/ProveIt | ModelRepPower.lean | 8198c893d572a68f80fd4e1e9fb34c78ff781773 |
| VladimirReshetnikov/ProveIt | ModelRepFinal.lean | 2f31982eee63a44e1bab0dd4ddd0ed3e38f07c93 |

No minimality, finite-foldness, practical witness bound, or native iPRA proof is claimed. The design favors an explicit ordinary polynomial and auditable proof over few unknowns.
