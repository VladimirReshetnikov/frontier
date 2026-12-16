# Subexponential exact counting for dense structured matrices

Research manuscript, 13 December 2026. Start with [the PDF](dense_counts.pdf). The entire source, including diagrams and references, is in [dense_counts.tex](dense_counts.tex).

## What is proved

The main reduction uses the Boolean contraction theorem specified as Input 2.1. It gives a deterministic bound of 2^O(n / sqrt(log n)) times a polynomial in the binary input length, using polynomial space. It applies to exact permanents and weighted Hamiltonian cycle sums on Toeplitz matrices and group convolution matrices, including sums and products of a bounded number of such matrices and a linear number of exceptional entries. Appendix A gives an alternative time argument. See [sources.md](sources.md) for the two external inputs and their provenance.

| Where to look | Question |
| --- | --- |
| Sections 1–2 | Which counting problems and bit precision are covered? |
| Sections 3–5 | How are multiplicities and determinant signs preserved? |
| Sections 6–7 | Why do Toeplitz and arbitrary finite group matrices qualify? |
| Sections 8–9 | When can one prescribe all symbol counts or exclude repeated cells? |
| Section 10.1 | How are distinct tour costs, witnesses and exact multiplicities recovered? |
| Section 10.2 | How does the bound apply to Spearman's rank correlation with ties? |
| Sections 11–12 | What was checked and which problems remain open? |

The proof is a proposed research result. The code exercises finite identities and independent enumerations. It does not implement the asymptotically fast external contraction routines, verify their proofs, or serve as a performance benchmark.

## Reproduction

Use Python 3.10 or newer with the standard library and assertions enabled. A C++17 compiler is needed only for regenerating the tree table. To build the paper use Tectonic with its TeX bundle or a full TeX Live installation. The provided PDF was built with Tectonic 0.17.0. The checks were run with Python 3.12.16 and the tree generator with GCC 14.2.

From the extracted directory run the following commands in a POSIX shell.

```sh
make hashes
make check > reproduced.txt
diff -u checks.txt reproduced.txt
make enumerate
make paper
```

The hash check applies to the distributed files before rebuilding. TeX engines may produce different PDF metadata and pagination. The enumeration target builds in a temporary directory, regenerates the entire CSV through order 15 and compares it byte for byte with the supplied file. It visits hundreds of millions of trees. The faster Python checks use the supplied CSV. For a short enumeration and direct checks without Make, run

```sh
python3 -B verify.py
python3 -B labels.py
python3 -B spectra.py
c++ -O3 -std=c++17 trees.cpp -o trees
./trees 10 > through10.csv
```

## Artifacts

- `transfer.py` implements individual powers, minors, site permutations, functional maps and small marked factorizations.
- `verify.py` checks the identities and rank coding against direct calculations and compares tree counts with published totals and separate determinant sums.
- `group_check.py` constructs and lifts a common block basis for the regular representation of the symmetric group on three letters. It runs within `verify.py`.
- `labels.py` tests three nonabelian character calculations and compares the exponential expansion of cell subsets with exhaustive enumeration.
- `spectra.py` tests the integer moment certificate and root-of-unity extraction against directly enumerated tours. It also checks joint rank histograms using exact integer coefficient packing.
- `trees.cpp` independently enumerates length-distinct spanning trees. Its optional argument is the largest vertex count, between 1 and 15 inclusive.
- `trees.csv` contains one row for each nonzero count indexed by vertex count, number of leaves and maximum degree. The unique one-vertex tree has zero leaves under the degree-one definition. For every larger order the two-leaf count is half the ordered graceful permutation count.
- `checks.txt` records the complete output of `make check`. The manifest `SHA256SUMS` covers every other distributed file.

