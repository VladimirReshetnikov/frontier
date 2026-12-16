# Balanced Contacts and a Universal Tetrahedral Enclosure Bound Below Eight

Research paper prepared for Vladimir Reshetnikov, 10 December 2026.

## Main result

For every convex body K in R^3, let m(K) be the minimum volume of a tetrahedron containing K. The paper gives the computer-assisted bound

    9/2 <= v_* := sup_K m(K)/|K| <= 9 (7/10)^(1/3)
                                    = 7.991136015683406... < 8.

The exact comparison with eight is `(9 (7/10)^(1/3))^3 = 5103/10 < 512`.

This improves the newest supplied report's endpoint `27000/3281 = 8.229198415117342...` by `0.238062399433936...`, reducing the remaining interval width above `9/2` by `6.3837418376...%`. Relative to the original mixed-area endpoint `144/17`, the interval-width reduction is `12.0750929383...%`. The lower endpoint is unchanged, and the exact optimum is not determined.

## Files

- `tetrahedral_balanced_contacts.tex` and `.pdf`: complete paper.
- `constants.tex`, `certificate_record.tex`: source files included by the main TEX file.
- `figures/projection_chains.pdf`: vector figure used in the paper; PNG preview also included.
- `depth_lower_10_7.bin`: main exact certificate.
- `verify_depth_lower.py`: independent Python integer verifier; standard library only.
- `verification.txt`: successful replay from the delivered directory.
- `depth_lower_search.cpp`: optional pure-integer C++ certificate generator.
- `depth_lower_7_5.bin`, `verify_lower_7_5.txt`: optional smaller certificate for threshold 7/5.
- `check_pair_identity.py`: optional floating-point diagnostic for the supplementary projection-chain identity; requires NumPy and SciPy and is not part of the proof.
- `make_figures.py`: optional figure generator; requires NumPy, SciPy and Matplotlib.
- `PROOF_AUDIT.md`, `SOURCES.md`, `SHA256SUMS.txt`: proof obligations, source record, and file hashes.

## Reproduce the finite proof

Run from this directory with ordinary Python 3:

    python3 verify_depth_lower.py depth_lower_10_7.bin

Do not use `-O` or `-OO`; the verifier rejects those modes because they disable assertion checks. No numerical solver, floating-point computation, or third-party library is used by this verifier.

Expected main statistics:

    tau=10/7
    scale=67108864
    depth_cap=71819684/67108864
    nodes=57521
    good_leaves=28711
    empty_leaves=50
    maximum_depth=28

SHA-256 of the main certificate:

    609da68867c3324fcb32f18277170b91e65e3a3b2c2864c069e17008195fd716

The optional quicker comparison is:

    python3 verify_depth_lower.py depth_lower_7_5.bin

It proves the weaker bound `9 (5/7)^(1/3)` using 11,551 nodes. The main result uses 10/7.

## Reproduce the PDF

With a standard LaTeX installation including the packages named in the source:

    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_balanced_contacts.tex
    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_balanced_contacts.tex

Keep the input TEX files and `figures` directory together. The prebuilt vector figure is included; no Python dependencies are required to compile the paper.

## Regenerate the certificate (optional)

    g++ -O3 -std=c++17 depth_lower_search.cpp -o depth_lower_search
    ./depth_lower_search 10 7 regenerated.bin
    python3 verify_depth_lower.py regenerated.bin

The generator is not required to trust the supplied certificate. The independent checker rebuilds the complete cover, bounds all row vertices, and rechecks every leaf with exact integers.

## Main mathematical reduction

1. Normalize a minimum enclosing tetrahedron so its facet-centroid tetrahedron P satisfies `P subset K subset -3P`, `m(K)=27|P|`, and `r=|K|/|P|`.
2. The auxiliary body `(1-t)P+tK subset K` supplies contacts with depths `sum a_i=2`.
3. Under the hypothetical inequality `r^3<27 tau`, one-contact corner competitors and individual pair-excursion competitors give two-sided bounds on every contact coordinate.
4. For `Y_ij=xi_ij+a_j`, the diagonal is zero, each row sums to three, and

       max(0,a_i+a_j-tau+1) <= Y_ij <= a_j+min(1,tau/(1+a_i)).

5. The sum F of the four three-contact corner values equals `tr(Y^3)/3`. It is affine in each row separately, so its minimum occurs at row-polytope vertices. This eliminates eight contact-coordinate variables.
6. The certificate proves `F>=4 tau` for every real sorted depth vector satisfying `sum a_i=2`, `(1+a_i)^2<=3 tau`, at `tau=10/7`. One corner is at least tau, contradicting `r^3<27 tau`.

The geometric arguments are proved in the paper. The exact finite verification is not a proof-assistant formalization of mixed-volume theory.
