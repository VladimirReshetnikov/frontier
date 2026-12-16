# Communication and matrix multiplication

[Topic](../README.md) · [Paper](euclidean_io_complexity.pdf) · [LaTeX source](euclidean_io_complexity.tex) · [Overview](../../../complexity-overview.pdf)

Use Section 2 for the two-level memory model, the square lower bound and the rectangular batch theorem. Theorem 2.5 distinguishes a cache-oblivious square algorithm with constant slack from packed tiles chosen with the cache parameters for rectangular batches. Even when the left matrix fits, charge for reading it and round the transfer count up to whole blocks.

See [matrix batches](../../../algebra-and-transforms/fourier-algorithms/complexity_results/README.md) for the arithmetic comparison. The spectral estimates and transfer bounds concern different resources.

## Archive Contents

- `euclidean_io_complexity.tex` — Complete, self-contained LaTeX manuscript (A4, `mathpazo` + TikZ).
- `euclidean_io_complexity.pdf` — Compiled PDF monograph.
- `io_spectral_complexity.py` — Executable reference simulator and exact algebraic verification library implementing:
  1. Characteristic-free bidegree-`(<=1, <=1)` jet quotient algebra `JetElement` over arbitrary fields (`fractions.Fraction` and finite fields including `GF(2)`), verifying `z * z^{-1} = 1` and subalgebra containment under nested rational divisions.
  2. Numerical grid for `tripod_io_lower_bound` on the normalized surface $D_*(a)=1$, with an exact threshold check for aligned thin products. For $AK≤3M$, a single product has $Ψ=\max(AK,KC,CA)/(3M)$.
  3. Block-transfer external-memory machine `ExternalMemoryMachine` and epoch-checkpointed reverse-mode Baur–Strassen transformer `EpochCheckpointedProgram` converting `(M, B)` rational scalar programs into `(6M, B)` gradient programs in `<= 7Q + (2M + 2n_in)/B + 7` block I/Os.
  4. Exact finite-field Full-Rate Hermite Simultaneous Spectral Repair `SimultaneousSpectralRepairWHT` over `GF(65537)`, reducing `2W` row Walsh–Hadamard transforms to `4 * s_exc << 2W` check/lift transforms with zero entrywise errors.
  5. Tall-cache external radix transposition `external_radix_transpose` and cache-oblivious Z-order recursive bilinear matrix multiplication `cache_oblivious_strassen_matmul`.
- `test_io_spectral_complexity.py` — Automated verification and empirical benchmark suite running all 5 test suites with exact assertions.
- `README.md` — This file.

## Building the PDF from Source

```bash
pdflatex -interaction=nonstopmode -halt-on-error euclidean_io_complexity.tex
pdflatex -interaction=nonstopmode -halt-on-error euclidean_io_complexity.tex
pdflatex -interaction=nonstopmode -halt-on-error euclidean_io_complexity.tex
```

## Running the Verification & Benchmark Suite

Requires Python 3.9+ with `numpy` and `scipy`:

```bash
python3 test_io_spectral_complexity.py
```
