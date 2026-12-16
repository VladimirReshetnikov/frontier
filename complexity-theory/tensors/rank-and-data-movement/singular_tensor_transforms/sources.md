# Source and dependency ledger

Research date: 13 December 2026, America/Los_Angeles.

## Imported result F: exact batched Fourier circuits

OpenAI, *The logarithmic exponent of finite Fourier transforms*,
24 November 2026, Theorem 1.1 (`thm:main`).

Repository snapshot:
`0a7d702ba75db81ba09de7600adeefcd637588c1`.

- [Exact model and theorem](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/intro.tex)
- [Full paper](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf)
- [Formalization scope](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/379.md)
- [Comparator interface](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/ExactFourier.lean)

The gate model charges au+bv, allows free scaled readouts, and permits
sharing gates between transforms. Admissibility requires that the group
order be invertible and the field contain a primitive root of the group
exponent. Both constants are uniform in group, field and batch size;
the upper constant depends on the fixed positive slack epsilon.

We read the theorem and model, formalization scope and Comparator
definitions. We did not build the full Lean development.
Comparator challenge declarations are statement interfaces with deliberate
placeholder proofs; they must not be confused with the implementation
proofs described by the repository.

## Imported result K: invertible fixed Kronecker powers (optional)

Tejasvi Singh Tomar,
*Lower bounds for inner product and Kronecker powers: composite moduli,
threshold gates, and linear circuits of every depth*.

- [Hexagon 2612.00225v4](https://hexagonmath.org/2612.00225v4)
- [PDF](https://hexagonmath.org/pdf/2612.00225v4)
- [arXiv 2612.00720v5](https://arxiv.org/html/2612.00720v5)

Corollary 5.11 supplies the relevant upper bound; Theorem 5.21 supplies
the lower bound conditional on the source's Hypothesis F, the imported
OpenAI Euclidean tensor-spectrum statement. These dependencies are
retained in our full trichotomy. Our elementary fixed-matrix reduction
does not use that hypothesis.

The discussion after Corollary 5.22, PDF page 57, and the open-problems
discussion on PDF page 136 exclude singular factors and heterogeneous
factor sizes from those stated lower bounds. This is a scope comparison,
not a guarantee that our theorem has no predecessor.

## Classical method

Alex Davydow and Sergey I. Nikolenko,
*Gate Elimination for Linear Functions and New Feebly Secure Constructions*
(2011), Section 3.

[Author-hosted PDF](https://logic.pdmi.ras.ru/~sergey/papers/DN11_LinearFeebly.pdf)

Used for context on substitution and gate elimination.
All gate-elimination statements needed for this paper are proved in full.

## Unresolved priority comparison

C. Zhao, *Rank-sensitive tensor-product transforms and fast subset
convolution*, Zenodo, 26 November 2026,
[DOI 10.5281/zenodo.24544731](https://doi.org/10.5281/zenodo.24544731).

This bibliographic record is present as reference 122 of Tomar.
We could not retrieve its full text through its DOI, Zenodo record/API
paths, metadata lookup, exact-title web searches, or relevant GitHub
citations. The source is not used as a theorem input, and no claim is made
about the absence of our results from its inaccessible contents.

## Requested research context

- [anthropics/formal-math](https://github.com/anthropics/formal-math):
  the README and exact #k-SAT interface were inspected.
- [openai/math](https://github.com/openai/math):
  the manuscript catalogue, Fourier results and scope documentation
  were inspected.
- [ProveIt web theorem catalogue](https://github.com/VladimirReshetnikov/ProveIt/tree/main/docs/theorems/web):
  used to discover and compare the relevant statements.
- The supplied complexity catalogue and six earlier research packages
  were inspected, including the later `dense_counts(2).zip` attachment.
  Their hashes are in `source_manifest.json`.
  The dense-counting manuscript's contraction-wire complexity is a
  different resource from the scalar linear-gate complexity here.

The final proofs use neither #SAT nor integer multiplication as an
additional assumption. The Fourier theorem was the most suitable
import for the selected circuit problem.

## Verification

The current project proves its new reductions on paper and checks them
with exact finite computations. It does not claim a new formal proof
assistant development, an independent re-verification of the external
theorems, empirical performance of the asymptotically fast circuits,
or a certified global priority result.

