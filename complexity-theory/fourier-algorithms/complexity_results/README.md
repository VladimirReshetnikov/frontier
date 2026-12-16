# Two papers on algebraic complexity

## Fast Fourier transforms on solvable groups and a lower bound for every finite group

Start with Theorem 1 in finite_group_fft.pdf. The circuit model is exact,
nonuniform and complex. The upper bound allows a choice of irreducible
bases. The lower bound holds in every basis. The last page lists the
external inputs used for each conclusion. The classical upper bound
does not need the recent results on tensor geometry.

## Sharp direct-sum bounds for rectangular matrix multiplication

Table 1 of matrix_batches.pdf gives the sharp constants for several size
budgets. The cost is the exponential growth rate along Kronecker powers.
An individual finite batch need not exhibit this saving in ordinary rank
or circuit size. This paper can be read independently of the first.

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
