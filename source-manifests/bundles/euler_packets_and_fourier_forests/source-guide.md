# Euler-factor comparisons and Fourier sums on forests

Two independent research notes based on the finite Fourier and prime-sum arguments in Vladimir Reshetnikov's ProveIt repository, at revision ce67454d4cffeda1deda91a351761ebf1b902655.

## The arithmetic result

Open **euler/euler_packet_queries.pdf** for the exact number of equality-bit queries needed to recover a disagreement density, the resulting obstruction for short prime windows, and algorithms that use full local Euler factors. The paper answers the extremality-promise question in the Euler-factor section of the repository article. It includes primitive common-conductor examples and computes the first separating prime for one of them.

The finite lower bounds and the chosen-direction reconstruction are unconditional. The noisy prime-window algorithm uses the repository's smoothed estimate under Dirichlet GRH. Its running time is polynomial in the size of the explicit character dictionary. The mathematical proofs are in the paper. The scripts illustrate finite cases.

## The forest result

Open **forest/forest.pdf** for the exact extremal sum over vertex weights for arbitrary complex Hadamard matrices on a forest. It also proves localization on a prescribed separator, constructs a single integral quadratic form for every cyclic modulus, and bounds the effect of a nonlinear relabeling on a triangle by its additive energy. These theorems use the guide's finite Fourier composition model and hold independently of GRH.

## Rebuilding the papers and repeating the checks

Use a standard TeX Live installation with pdfLaTeX. Run each command from the indicated subdirectory. Compile twice for cross-references.

    cd euler
    pdflatex euler_packet_queries.tex
    pdflatex euler_packet_queries.tex
    python3 check_euler_packets.py

    cd ../forest
    pdflatex forest.tex
    pdflatex forest.tex
    python3 verify_forest.py

The file triangle.tex is included by forest.tex. Each subdirectory has a verification.txt containing its script's output. Both Python scripts use only the standard library. The forest script uses a stated numerical tolerance for one example involving complex phases. The other checks use exact arithmetic. The new proofs are written in TeX. The cited Lean files are upstream sources.
