# The odd-order excess in asymptotic tensor rank

The PDF is ready to read. The TeX file is self-contained, including the
two diagrams and bibliography. Run the following command in the extracted
directory to rebuild it. Tectonic may download packages on its first run.

    tectonic odd_tensor_rank.tex

## Reading guide

- Theorem 1 gives the asymptotic order of the excess in Zhou's Problem 8.3.
  The proof is in Sections 2–4. It leaves the exact leading constant open.
- Theorem 2 connects the problem to the total gate count for bilinear maps.
  Sections 5–7 give the proof and an explicit range of equality.
- Theorem 9 gives a sharp-order rate for matrix stabilization and a
  sufficient condition for eventual equality.

## Checks

The following optional command uses Python 3 with SymPy (tested on 1.14.0).

    python3 check_identities.py

The script verifies the algebra of the ellipse and mass tests, series
coefficients, two quadratic optimizations, rectangular examples and small
partition cases. It does not verify the spectral theorems or the complete
proof. The paper records all external inputs and the scope of the results.
