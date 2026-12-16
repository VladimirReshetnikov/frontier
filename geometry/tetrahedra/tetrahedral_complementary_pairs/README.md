# Complementary Excursion Splittings and Sharper Tetrahedral Enclosures

For `m(K)` the minimum volume of an enclosing tetrahedron of a 3-dimensional convex body `K`, this paper proves the computer-assisted inequality

    9/2 <= sup_K m(K)/vol(K) <= 9*(40/61)^(1/3)
                              = 7.81902427678725741634...

The strongest of the three supplied reports has endpoint `9*(2/3)^(1/3) = 7.86222418262668982142...`. The decrease is about 0.04319990584, reducing the remaining interval width above 4.5 by about 1.284861%. The exact optimum is not settled. The two-case intermediate theorem at threshold 303/200 gives 7.8361901371015157... and is faster to reproduce.

## Contents

- `tetrahedral_complementary_pairs.tex`, `verification_table.tex`, and `tetrahedral_complementary_pairs.pdf`: complete 17-page paper, including the continuous geometric reduction, new graph argument, exact interval proof, comparisons, lower endpoint, and limitations.
- `verify_61_40.cpp`: primary complete exact verifier. The cap-graph and depth subdivisions are reconstructed deterministically, without an external certificate.
- `verify_303_200.cpp`: simpler exact verifier of the intermediate bound.
- `verification_61_40.txt`, `timing_61_40.txt`, `verification_303_200.txt`: records of successful executions. Only comments and an explicit standard include were edited in the main C++ source after its recorded run; the delivered source was compiled successfully. The delivered intermediate source was rerun.
- `verify_constants.py`, `verification_constants.txt`: exact rational comparisons, root brackets and count checks.
- `replay_balanced_contacts.txt`, `replay_below_eight.txt`, `replay_weighted_cycles.txt`: successful replays of the principal verifiers in all three input archives.
- `PROOF_AUDIT.md`, `SOURCES.md`, `SHA256SUMS.txt`: scope, provenance, checksums.

## Reproduce the theorem

From the extracted directory, with GCC or Clang supporting signed `__int128_t`:

```sh
g++ -O3 -std=c++17 verify_61_40.cpp -o verify_61_40
./verify_61_40
g++ -O3 -std=c++17 verify_303_200.cpp -o verify_303_200
./verify_303_200
python3 verify_constants.py
```

Keep assertions enabled (do not use `-DNDEBUG`). Use the main verifier's default graph subdivision depth of 12 for the published counts. The main run visited 14,958,898 nodes in total, with 7,476,956 proved leaves and 46,701 empty leaves. It took 165.4 seconds in the preparation environment; the intermediate run took about 8 seconds. Actual runtimes depend on the hardware. A failed check or unresolved leaf aborts the proof. All proof comparisons use integers; timing is informational.

## Build the paper

```sh
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_complementary_pairs.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_complementary_pairs.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_complementary_pairs.tex
```

The supplied table TEX file must be kept alongside the main TEX. The graph figure is built directly in LaTeX; no external images are required. A complete PDF is included.

## Proof scope

The geometric argument uses standard mixed-volume identities and the facet-centroid condition, with their needed consequences proved in the paper. The algebraic check proves an inequality over real depth and contact domains, not over sampled bodies. The certificate is not a Lean or Rocq formalization, and the intermediate result is not a separate verification of the stronger threshold. Bibliographic priority beyond the supplied reports is not claimed.
