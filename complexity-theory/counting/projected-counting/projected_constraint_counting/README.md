# Projected counting at the subexponential SAT scale

Research note, December 2, 2026.

## Files

- `paper.tex`, `paper.pdf`: complete mathematical manuscript (15 pages).
- `check_projector.py` checks the sharp finite-difference construction and its leading difference on 584 small tables and precisions, covering 80,976 residue evaluations.
- `verify.py` uses the alternative majority construction described after Theorem 4.2. Its deterministic standard-library checks include a reference CNF polynomial-gate compiler and an exact DPLL model counter for small instances. The graph tests verify the ordered-tuple and rooted signed identities, and the joint interpolation construction.
- `verification.txt`: recorded output of `python3 verify.py`.
- `example_modular_gate.cnf`: DIMACS instance from the composed modular-gate test (exact count is odd).
- `SOURCES.md`: source URLs, inspected catalog paths and blob IDs, assumptions and novelty scope.
- `Makefile`: rebuild paper and run finite checks.
- `SHA256SUMS`: hashes of the deliverables (not including itself).

## Main results

Assuming the catalogued uniform bounded-width exact CNF-counting result AF-E01, the paper proves an explicit compiler for modular counting truth predicates with a variable budget linear in the sum of the original private variable counts. The compiled CNF at precision `q^s` has `O(q s B)` variables; its local clause width increases by at most a constant. Theorem 4.2 constructs an integer polynomial of least possible degree `s(q-1)` for every nonconstant Boolean table on the residues modulo a prime `q`, with output correct modulo `q^s` on all nonnegative inputs. The degree lower bound concerns this polynomial model.

With the classical linear-size pairwise-independent hashing input, the compiler yields randomized relative counting at `2^{O(B log log B / sqrt(log B))}` time for fixed prime and clause width, suppressing polynomial factors. Arbitrary dense induced list-permutation systems (including bipartite induced subgraphs, signed-graph balance and finite-group synchronization) and bounded-arity affine gates are covered. The exact integer graph algorithms handle small aggregate component counts via an ordered-tuple polynomial, and fixed induced-path-free classes via canonical component roots and signed cancellation. Growing alphabets up to `(log n)^(1/2-gamma)` for any fixed positive `gamma < 1/2` remain in a subexponential regime under the stated graph hypotheses. Bounded affine nullity has a separate exact interpolation algorithm. The exact regimes also yield exact uniform sampling by unranking.

## Reproduction

```sh
python3 verify.py
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
```

The Python code does **not** implement the imported subexponential model counter or the linear-size hashing construction. It is a finite regression test and small-instance reference, not an optimized implementation or a benchmark of the asymptotic exponents. No Lean formalization is supplied. The proofs of the new deductions are in the manuscript.

## Scope

The research is conditional on the stipulated upstream claims. Exact integer counting for arbitrary dense graphs without a component or path restriction is not established. Relative counting is randomized. The inspected catalog includes the local connectivity-gate paper, which supplies the predecessor signed selector and component-count technique. The new ordered-tuple construction addresses variable witness multiplicities and cycle monodromy, not merely graph connectivity. Novelty is assessed relative to the inspected sources, not certified against all literature or all repository files. No repository writes were made.
