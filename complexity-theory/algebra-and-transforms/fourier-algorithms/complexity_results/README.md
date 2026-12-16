# Finite group transforms and matrix multiplication batches

[Fourier algorithms](../README.md) · [Overview](../../../complexity-overview.pdf)

## Fourier transforms on finite groups and lower bounds for unrestricted batches

[Paper](finite_group_fft.pdf) · [LaTeX source](finite_group_fft.tex)

Theorem 1 compares a basis-independent lower bound with the constructive solvable case. Use Theorem 17 for the degree estimates, Theorems 19–20 for arbitrary batch size and low-rank or sparse perturbations, and Corollary 27 for unequal orders. See [Bruhat cells](../fourier_extensions/README.md) for additional families and [group convolution](../nonabelian_harmonic_complexity/README.md) for multiplication.

Run [check_fft.py](check_fft.py) for small-group identities and [check_folds.py](../fourier_extensions/check_folds.py) for finite folded transforms.

## Sharp direct-sum bounds for rectangular matrix multiplication

[Paper](matrix_batches.pdf) · [LaTeX source](matrix_batches.tex)

Theorem 1 gives the sharp loss between joint asymptotic rank and the sum of individual costs. Theorem 6 characterizes the extremal shapes, Corollary 7 treats near equality and Theorem 8 gives optimal probes. For the cost of moving the data through memory see [communication bounds](../../../tensors/rank-and-data-movement/euclidean_io_complexity/README.md).
## Build

Both TeX files include their own diagrams and bibliographies. In the
extracted directory, run the following commands with Tectonic.

    tectonic finite_group_fft.tex
    tectonic matrix_batches.tex

A first build may download standard TeX packages. The supplied PDFs
are ready to read without a TeX installation.

## Reproduce the examples

Use Python 3.11 or later. The first script uses SymPy (tested with
1.14.0). Run it with assertions enabled. The second uses the standard
library only.

    python3 check_fft.py
    python3 batch_bounds.py

The Fourier checks use exact arithmetic on several small groups,
including a twisted algebra for S4. The second script returns enclosing
intervals for the separate cost S, joint cost P and ratio D. For example,
the following command changes the side lengths and uses a finer grid.

    python3 batch_bounds.py --mesh 512 32,32,1 32,1,32 1,32,32

The mesh must be a positive power of two. A triple a,b,c denotes the
product of an a by b matrix and a b by c matrix.

The scripts check finite examples. The asymptotic claims rest on the
arguments and cited inputs in the papers. The new proofs have not been
formally verified, and no claim of priority is certified.
