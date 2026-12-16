# Mixed-area support deficits and refined contact certificates for tetrahedral enclosure

## Main theorem

For every compact convex body K in R^3 with nonempty interior, the minimum volume m(K) of an enclosing tetrahedron satisfies

    m(K) <= (108/13) |K|.

Thus 9/2 <= v_* <= 108/13 = 8.307692307692..., where v_* = sup_K m(K)/|K|. The normalized volume r satisfies r >= 13/4. The previous supplied best bound was 144/17 = 8.470588235294.... The improvement in the upper endpoint is 36/221 = 0.1628959276..., and the interval width above 9/2 decreases by 4.102564... percent.

The proof uses the corner-triangle inequality of the mixed-area report, plus a new normal-skeleton support-deficit inequality, one-contact coordinate restrictions, a stronger elimination of the fourth depth, and additional corner interpolations. The older normal-skeleton report motivates the new use of support deficits. Both geometric ingredients are proved in the paper. No earlier certificate is required.

## Contents

- `paper.tex`, `result.tex`, `paper.pdf`: complete paper and exact constants (10 pages).
- `certificate.bin.xz`: complete TETCERT3 binary tree for R=13/4.
- `verify.py`: independent Python standard-library checker with arbitrary-precision integer arithmetic.
- `verification.txt`: actual checker output for the main certificate (2,330,007 nodes, 1,165,004 leaves).
- `search.cpp`: C++ exact-integer branch-and-bound tree generator; only the independently checked tree is needed for the proof.
- `certificate_smaller.bin.xz`, `verification_smaller.txt`: separately verified auxiliary result R=103/32, v_* <= 864/103.
- `PROOF_AUDIT.md`, `SHA256SUMS.txt`: proof dependencies, limitations, integrity hashes.

## Reproduction

From this directory (do not use Python's `-O`, which disables assertions):

```sh
python3 verify.py certificate.bin.xz
python3 verify.py certificate_smaller.bin.xz  # optional, weaker result
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
```

The verifier covers real intervals, not a finite mesh of configurations. No floating-point arithmetic is used in the proof predicates. The main tree can take a few minutes to check depending on CPU. For optional regeneration on a little-endian machine with GCC or Clang supporting `__int128`:

```sh
g++ -O3 -std=c++17 -o search search.cpp
./search 13 4 regenerated.bin 10000000
python3 verify.py regenerated.bin
```

The arguments are numerator and denominator of R, output filename, and maximum number of nodes (0 disables the limit). The search writes a partial tree if aborted; **only a successful exit followed by successful verification is evidence of a bound**. The binary format is the 8-byte magic `TETCERT3`, two signed 64-bit little-endian integers n,d, and a sequence of unsigned 16-bit little-endian preorder tokens. See the paper for the exact leaf semantics. On the generating machine, the C++ search used 24-bit fixed-point endpoints and 128-bit products; the verifier uses Python unbounded integers. The final certificates were checked as raw files before lossless compression.

## Limitations

This is a computer-assisted proof, not a Lean/Rocq formalization. The mathematical argument for normalization, arc sums, corner competitors, and support deficits is supplied in the paper; the verifier checks the finite covering only. The targeted literature search was not exhaustive and no priority claim is made. No improvement of the conjectured lower endpoint 9/2 is asserted. A trial at R=105/32 reached the ten-million-node cap; a trial at R=33/10 was unresolved at the depth cap. Neither incomplete trial is used in the proof or included as a certificate.
