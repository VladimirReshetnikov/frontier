# Singular Tensor Transforms

**Exact reductions and sharp complexity transitions**  
Research manuscript, 13 December 2026.

The complete paper is in `singular_tensor_transforms.pdf`;
its standalone LaTeX source is `singular_tensor_transforms.tex`.

## Main result

For square local factors A_i of order q_i, rank 1 <= r_i < q_i, bounded
local ranks r_i <= b, and no zero columns, tensor them with an admissible
finite abelian Fourier transform F_G of order n. Write

    N = n product(q_i),  R = n product(r_i),  T = (tensor A_i) tensor F_G.

Using the cited batched Fourier theorem, the paper proves, for every eps > 0,

    Omega_b(N + R sqrt(log n))
       <= C(T)
       <= O_{b,eps}(N + R (1+log n)^(1/2+eps)).

Thus if R/N = (log n)^(-alpha+o(1)), the optimal logarithmic exponent in
C(T)/N is max(0, 1/2-alpha). A fixed margin alpha > 1/2 gives Theta(N).
Linear size at the exact critical endpoint is not claimed.

## Elementary results proved here

- **General core transfer.** For any square core B, put J=product(r_i),
  Delta=N-nJ and L_b=2b^2-1. The absolute difference between
  C((tensor A_i) tensor B) and C(I_J tensor B) is at most L_b Delta.
  If all columns are active, C(T) >= Delta, giving a two-sided equivalence.
- **Optimal dense adapter order.** Sort local factors by
  1 + 2 q_i (r_i-1)/(q_i-r_i).
- **Exact column duplication.** If a matrix has a active columns in c
  projective classes, C(M)=a-c+C(M_red).
- **Exact rank-one blocks.** For direct sums of full-support rank-one
  local blocks, C(T)=N-R+C(I_J tensor B) exactly.
- **All fixed matrices.** For any nonzero rectangular A, let a be its
  active columns, d its projective nonzero row types, r its rank, and
  h=max(a,d). If h>r, C(A^tensor_power)=Theta_A(h^tensor_power).
  Otherwise the matrix reduces exactly to an invertible square core.
  A separate imported invertible theorem completes the last case.

The model is exact, acyclic, binary weighted linear gates over a field;
free scaled readouts, fanout and coordinate permutations are allowed.
The paper distinguishes this from bit time, numerical computation, and
Boolean circuits. Local coefficients are fixed circuit data.

## Dependencies and status

The general transfer, exact identities, and elementary fixed-matrix
classification are proved in the paper without external complexity inputs.
The Fourier specialization imports OpenAI's batched Fourier theorem.
The optional full fixed-matrix trichotomy also imports Tomar's invertible
Kronecker theorem, including its stated Hypothesis F dependency.

The exact programs check finite algebra and actual compiled circuits.
They do not implement the imported fast Fourier algorithm or recheck
its lower-bound proof. No new Lean formalization is supplied.

Priority is not certified. A directly relevant Zhao note was identified
but could not be retrieved; the paper records this explicitly.
The proofs do not depend on that note.

## Reproduce the checks

Python 3.10 or later; standard library only:

    python3 code/verify.py
    python3 code/taxonomy_check.py

The readable and machine-readable reports are already included in `code/`.
The deterministic seed is 20261213.

Highlights:

- 272 exhaustive rank-one tensor cases over F_3 and 32 varied exact cases;
- 14,766 schedule permutations across 104 profiles;
- 2,000 random circuits and 321 actual redundant-column eliminations;
- independently computed minimum XOR costs for all 4,096 binary 4 by 3 matrices;
- all 673 nonzero binary matrices of shapes up to 3 by 3 for the taxonomy;
- 80 ternary matrices and 27 rational taxonomy cases.

## Build the PDF

With Tectonic:

    tectonic --keep-logs singular_tensor_transforms.tex

Or with a standard pdfLaTeX installation:

    pdflatex -halt-on-error singular_tensor_transforms.tex
    pdflatex -halt-on-error singular_tensor_transforms.tex

The analytic figure is included. To regenerate it, install NumPy and
Matplotlib and run:

    python3 make_figures.py

`python3 build.py` chooses an available TeX compiler.
`make check` runs both exact test suites.

## Files

- `singular_tensor_transforms.tex`: complete paper and bibliography.
- `singular_tensor_transforms.pdf`: compiled paper.
- `code/model.py`: exact matrices, factorizations and circuit compiler.
- `code/verify.py`: principal verification suite.
- `code/taxonomy_check.py`: arbitrary-matrix taxonomy checks.
- `code/*checks.json`, `code/*checks.txt`: recorded results.
- `figures/phase_diagram.pdf`, `figures/phase_diagram.png`: analytic phase diagram.
- `make_figures.py`: reproducible figure source.
- `sources.md`, `source_manifest.json`: evidence and dependency ledger.
- `build.py`, `Makefile`: build helpers.
- `verification_summary.json`: build, review, and test scope record.
- `SHA256SUMS`: checksums of the delivered package files.

