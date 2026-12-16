# Minimum cuts for circuits, maximum cuts for tensor rank

The 22-page PDF is ready to read. The TeX file includes its diagram
and bibliography. Rebuild in this directory with

    tectonic cuts_and_circuits.tex

A first run may fetch TeX packages.

## Guide

- Theorems 1 and 2 give the circuit decomposition and the sharp exponent
  for a dense change of variables. Theorem 7 handles fixed orthogonal
  substitutions with arbitrary complex constants.
- Theorem 3 gives the exact rank correction for a dominant edge.
  Its proof in Sections 4 and 5 gives a sufficient threshold in (17).
- Theorem 12 extends the grouping result to nested sums and products.
  Theorem 15 recovers matrix-block sizes from exact rank data.

## Reproducibility

Run the following checks with Python 3.9 or later. No packages are needed.

    python3 verify_circuits.py
    python3 verify_rank.py

The first checks specialization, contraction and substitution by comparing
polynomial coefficients. The second uses rational arithmetic for grouping
and Cayley differential tests. It uses high-precision decimal arithmetic
for the two-group example. It checks the partition formula against explicit
groupings. It does not compute high-order tensor rank independently.

This is a mathematical manuscript and has not been formally verified.
The reference list and Section 8 identify external inputs.
