# Common denominators for blocks of π

The 24-page paper develops a weaker consequence of normality, proves a sharper local statement about the digits of π under an identified arithmetic input, and shows why that input alone cannot force normality. Simple and full normality of π remain unresolved here.

## Reading guide

- Sections 1–4 contain the common-denominator law, its proof and the comparison with uniform digits.
- Sections 5–7 prove joint counts for several windows, asymptotics for rational points in the actual digit cylinders, and distribution laws when the multiplier is chosen uniformly from an interval.
- Section 8 constructs sparse fields satisfying the integer Subspace Theorem. Its last theorem allows arbitrarily slow superlinear growth of factor complexity.
- Section 9 gives an equivalent condition on rational BBP phases. The limiting estimate required by this condition has not been proved.
- Sections 10 and 11 review the six manuscripts and the linked research and describe exact finite checks.

## Assumptions

The applications to π take the integer curve-period Subspace Theorem as an imported theorem. The paper specifies its exact mathematical statement, distinguishes the implementation from the comparison statement, and links to the requested commit. No independent Lean build or formalization of the new arguments was performed. The sparse counterexample uses the classical algebraic Subspace Theorem and a separate proof in Section 8.

## Reproduction

Run these commands from the unpacked directory.

    python3 verify.py
    tectonic pi_common_denominators.tex

Python 3.10 or newer with assertions enabled is sufficient for verification. No Python packages, network access, external digits or input archives are needed. The largest calculation sums 131,104 terms with integer rounding and can take a minute or more. The output overwrites checks.json. All decisions on rational grids, minima and BBP neighbors are made with integers or exact fractions. The reported logarithms are numerical summaries. The checks do not establish any limiting law.

The paper is a single LaTeX source file. Its figure uses TikZ. Tectonic with the usual package bundle or a full TeX Live installation with latexmk -xelatex can compile it. For a direct XeLaTeX build run the engine three times so cross-references and contents stabilize.

## Contents

- pi_common_denominators.tex and pi_common_denominators.pdf contain the paper.
- verify.py and checks.json contain the finite verification and its recorded results.
- sources.json records 14 pinned repository URLs and Git blob identifiers. The links under openai/math use commit 2c4c41bc28c6b9ea621a8ca587988cfff55c269c. The ProveIt links use 734ca6d57353663146439e54b2dacb56b54c7079.
- inputs.json records the archive and main source SHA-256 digests of the six supplied manuscripts. The manuscripts and third-party code are not bundled.
- SHA256SUMS covers the other files in this directory. To check a fresh extraction on a system with GNU coreutils, run sha256sum -c SHA256SUMS before rebuilding.
