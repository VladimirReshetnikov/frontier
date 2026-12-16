# Euler-factor agreement and Fourier zeros

## The papers

**euler/euler_rigidity.pdf** proves that the maximum density of primes with agreeing complete Euler factors for two inequivalent Artin representations over Q is 1 − 1/(2d²) in both dimensions d and d+1, whenever d is a power of two at least 4. Reducible representations are included. The proof also determines which dimensions attain Serre's trace bound for complete factors and gives a formula for the first differing coefficient at trace equality. A worked degree-five example uses two explicit quartics and a quadratic twist.

**fourier/fourier_radius.pdf** proves constant-factor NP-hardness for the distance from the origin to the closest zero of a specified real Laplace eigenfunction on the standard flat torus. The eigenvalue is 9, the origin is a global maximum and the dimension is part of the input. The paper also proves hardness for the support radius of positive Fourier cancellation, and a counting result when a nearest zero is known.

Both papers build on open questions in the ProveIt article at commit 1cc12846e422a552c874341eb0f718f426535be2. The proofs require neither RH nor GRH. Each PDF and its corresponding TeX sources are in the same directory.

## Rebuilding the papers

Run pdfLaTeX twice from the corresponding directory. The .inc.tex files are parts of the main sources and must stay in the same directory.

    cd euler
    pdflatex -halt-on-error euler_rigidity.tex
    pdflatex -halt-on-error euler_rigidity.tex

    cd ../fourier
    pdflatex -halt-on-error fourier_radius.tex
    pdflatex -halt-on-error fourier_radius.tex

A standard TeX Live distribution with the AMS packages, Latin Modern, microtype, geometry, booktabs, xcolor and hyperref suffices.

## Reproducing the exact arithmetic

Run the following commands from the top of the extracted archive with Python 3.9 or later. All scripts use the standard library.

    python3 euler/check_examples.py
    python3 euler/check_fields.py
    python3 fourier/check_fourier.py
    python3 fourier/check_sparse.py
    python3 fourier/build_eigenfunction.py --example fano
    python3 fourier/build_eigenfunction.py --example fano-minus-one

The text files alongside the scripts record the checked outputs. The first program compares power sums in cyclotomic rings for the Heisenberg examples through dimension 16. The second checks all 1920 reduced residue classes for the explicit quartic construction. The Fourier scripts use rational arithmetic to check the exact distances for two hypergraphs, all local reflection tables, and the weighted frame identities for the resulting eigenfunctions.

To obtain every cosine coefficient and frequency of the 54-dimensional eigenfunction with ten nearest zeros, run

    python3 fourier/build_eigenfunction.py --example fano-minus-one --json

To build an eigenfunction from another hypergraph, pass --input GRAPH.json in place of --example. The input is a JSON array of triples of distinct nonnegative integer vertex labels. Add --json for the full polynomial.

The manuscripts contain the general proofs. The exact computations check the finite examples and constructions. The papers have not been formalized in Lean or independently peer reviewed.
