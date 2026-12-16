# The first differing prime and other transfers from the Dirichlet GRH project

Start with **01-observation-horizon/observation_horizon.pdf**. Four papers, totalling 18 pages, give the proofs. Each folder contains the corresponding editable LaTeX.

## 1. The first differing prime is an exact observation horizon

Integrate independent proper complex Gaussian waves with the ordinates of a primitive Dirichlet L-function as frequencies. For two nonprincipal characters of equal conductor and parity, the observed continuous path laws agree through the logarithm of the first differing prime. They are mutually singular on every longer interval. Every fixed finite sampling grid has a positive Gaussian density for both models. The paper proves almost sure prime readout, a central limit theorem for finite-mesh error, and a quadratic-twist construction that prescribes exactly which binary linear measurements become observable. Its four explicit characters of conductor 67721 reveal their two bits successively after log 3 and log 7.

## 2. Prime powers in the covariations of a stationary zeta process

For the real stationary process already considered in the article's section on arithmetic tangents, the lagged quadratic covariation of one path reproduces the prime-power coefficients simultaneously at every positive lag. The paper bounds the deviation from the deterministic triangular profiles uniformly on compact positive lag intervals and identifies the finite part of ordinary quadratic variation.

## 3. The connected periodic Cayley walk of minimum degree

For primes p congruent to 3 modulo 4, the least outdegree at spectral spacing p times the square root of minus p on the additive group of three-dimensional space over the prime field is (p²−1)/2. All minimizers are linearly equivalent to the walk on symmetric two-by-two matrices with allowed nonzero steps vvᵀ. This settles the first test case in the merged article's oriented Cayley walks question. It uses the quadratic Gauss transform and holds unconditionally.

## 4. Quantum codes from pairwise quadratic residues

A single list of n+k small primes specifies all edges of a graph code by quadratic residue symbols. For fixed rate R and relative distance δ with R + H₂(δ) + δ log₂(3) < 1, the proof realizes pure binary stabilizer codes of that rate and distance, up to integer rounding, with primes of size O(n² log² n). The family attains the quantum Gilbert–Varshamov region with O(n log n) bits of description. The included 17-prime list gives a verified [[15,2,4]] example. The asymptotic construction is probabilistic.

## Reproduction

Use Python 3.10 or later. Only the standard library is needed. From the archive root run the following commands.

    python3 01-observation-horizon/check_horizon.py
    python3 03-cayley-walks/check_cayley.py
    python3 04-prime-quantum-codes/check_prime_graph.py

Each script's output is included as verification.txt in its folder. For a TeX Live installation with the listed packages, run pdflatex twice on each main .tex file from that paper's directory. Keep horizon_clt.tex alongside observation_horizon.tex.

The optional finite certificate HorizonExample.lean was checked with Lean 4.35.0 and Mathlib commit 56a005855ea17e0b0958f73ec801ae140b0a1679. In a matching Mathlib project run lake env lean /absolute/path/to/HorizonExample.lean. This file checks the primes, product and modular powers for the two-bit example. The general theorems are proved in the papers.

The analytic papers identify the precise critical-line input from the supplied repository. The upstream GRH project was not independently rebuilt. Each paper gives the closest comparisons located and distinguishes its deductions from previously stated conclusions. Publication priority remains unverified.
