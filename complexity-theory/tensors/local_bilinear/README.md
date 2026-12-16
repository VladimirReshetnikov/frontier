# Fast bilinear transforms with local constraints

Research manuscript and reproducible finite checks, December 13, 2026.

## Main result

Let N = d^n. Two arbitrary numerical arrays are indexed by words of length
n over a fixed alphabet. A fixed rational weighted automaton assigns a
coefficient to each triple (x, y, z) by reading the triples of letters
synchronously. The task is to compute every output

    C[z] = sum_(x,y) A[x] B[y] K(x,y,z).

The paper proves:

- For every fixed positive epsilon, N^(10161/8503 + epsilon) rational
  arithmetic operations, arithmetic depth O(log N), and linear table space.
- With signed B-bit integer inputs, exact bit time
  O(N^(10161/8503 + epsilon) M(B + log N)) and working space
  O(N (B + log N)) bits.
- For each fixed finite-state kernel, one effective algorithm with time
  N^(10161/8503 + o(1)) M(B + log N) and the same linear bit space.
- The same fixed-epsilon upper bound for fixed local tensor palettes on
  bounded-degree graph families that admit efficient cuts into bounded pieces
  after deleting an arbitrarily small fraction of edges. This includes grids
  of each fixed dimension and bounded-degree planar graphs.
- Exact equality between the worst finite-state arithmetic-circuit exponent
  and the universal asymptotic rational tensor-rank exponent, already over
  binary words.

The numerical exponent is imported from the versioned universal-rank theorem
of Alman, Michałek, and Vassilevska Williams. The new contribution is the
structural transfer to finite-state and spatial interactions, the exponent
characterization, and the uniform exact bit/space implementation. The paper
does not claim a new universal tensor-rank bound.

## Files

| File or directory | Purpose |
|---|---|
| local_bilinear.pdf | Complete compiled paper |
| local_bilinear.tex | Complete editable LaTeX source |
| references.bib | Bibliography |
| sources.md | Primary sources, pinned revision, input scope, attachment comparison |
| proof_review.md | Review checklist and issues resolved before release |
| evaluator/ | Exact rank certificates, recursive evaluator, modular arithmetic, demo and tests |
| structural_checks/ | Independent conditioning and binary-encoding tests |
| Makefile | Build and verification commands |
| SHA256SUMS | Manifest for the delivered contents |

## Rebuild

Use a standard LaTeX installation with the packages listed in the source,
or Tectonic:

    make pdf

The delivered PDF was compiled with Tectonic. The build uses BibTeX
automatically. The Makefile falls back to latexmk when Tectonic is absent.

## Reproduce the finite checks

Python 3.10 or newer is sufficient; no external Python packages are required.

    make check
    make demo

The structural suite records 36,300 exact rational assertions, including
explicitly labelled vector and coordinate comparisons. The evaluator suite
checks 3 certificates, 81 exhaustive signed vector pairs, 160 mixed products
and 160 modular reconstructions, 72 automaton transforms, 120 inverse checks,
and additional certificate, rational-weight, permutation, and rejection cases.

The exact logs are provided in both verification directories. The demo prints
all input and output entries.

## Implementation scope

The Python code is a small-instance checker and certificate evaluator. It does
not implement a practical universal-rank compiler, supply the enormous rank
certificates needed for the asymptotic exponent, or implement the imported
integer multiplier. Missing automaton-block certificates use an explicitly
identified dimension-squared slice decomposition. There is no claim that
Python timing measures the theoretical speedup.

The proofs in the paper are mathematical reductions and have not been
formalized or independently refereed. Finite checks support the implemented
identities; they are not a proof of the asymptotic theorem. Read the exact
external-input statements and model restrictions in the paper.

In particular, the automaton or local palette is fixed, the clean coefficient
bound uses integer arrays or a common denominator, and weighted automata
count accepting runs. The lower bound is for arithmetic circuits, not
unrestricted bit algorithms.
