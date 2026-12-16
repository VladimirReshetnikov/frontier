# Euclidean Spectral Tensor Geometry in Memory Hierarchies

**Subtitle:** Refutation of the Hong–Kung and Aggarwal–Vitter I/O Conjectures and Exact Communication Laws for Matrix Multiplication, Linear Algebra, and Fast Transforms

## Archive Contents

- `euclidean_io_complexity.tex` — Complete, self-contained LaTeX manuscript (28 pages, A4, `mathpazo` + TikZ).
- `euclidean_io_complexity.pdf` — Compiled publication-ready PDF monograph.
- `io_spectral_complexity.py` — Executable reference simulator and exact algebraic verification library implementing:
  1. Characteristic-free bidegree-`(<=1, <=1)` jet quotient algebra `JetElement` over arbitrary fields (`fractions.Fraction` and finite fields including `GF(2)`), verifying `z * z^{-1} = 1` and subalgebra containment under nested rational divisions.
  2. Curved-simplex spectral tripod optimizer `tripod_io_lower_bound` over `D_*(a) = a_1 + a_2 + a_3 - (a_1^{-1} + a_2^{-1} + a_3^{-1})^{-1} <= 1`, including automatic streaming face collapse when `A*K <= 3*M`.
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
