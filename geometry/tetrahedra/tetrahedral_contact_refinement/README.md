# A quantitative depth gap and a sharper tetrahedral enclosure bound

## Result

Every three-dimensional convex body K has an enclosing tetrahedron of volume at most

    9 * (20/31)^(1/3) * volume(K)
    = 7.776758455157885236342134663190432198... * volume(K).

Together with the parallelepiped obstruction, this gives

    4.5 <= v_* <= 9 * (20/31)^(1/3).

The strongest supplied report has endpoint 9*(2/3)^(1/3). The improvement is approximately 0.08546572747, reducing its remaining interval width by approximately 2.54194018%.

## Contents

- `tetrahedral_contact_refinement.pdf`: the complete paper.
- `tetrahedral_contact_refinement.tex`: complete TeX source; the two figure PDFs are in `figures/`.
- `code/verify_upper_155.cpp`: the primary exact finite verifier.
- `code/verify_centroid155_independent.cpp`: separately implemented exact verifier, with optional GMP arithmetic.
- `code/verify_depth_gap.py`: exact rational checks for the analytic depth-gap constants.
- `code/verify_latin_ceiling.py`: exact quadratic-field verification of the relaxed-family obstruction, including continuous interpolation.
- `code/verify_constants.py`: constants, five-rectangle coverage comparisons, and complete verification-record checks.
- `code/make_figures.py`: optional illustrative plots; plots are not proof premises.
- `verification/`: complete verification logs, per-case counts, and audit records.
- `PROOF_AUDIT.md`, `SOURCES.md`, and `SHA256SUMS.txt`: proof scope, provenance, and file hashes.

## Reproduce the proof checks

The small checks use Python 3 and its standard library only:

```sh
python3 code/verify_constants.py
python3 code/verify_depth_gap.py
python3 code/verify_latin_ceiling.py
```

The full primary finite verification requires GCC or Clang with C++17 and 128-bit integer support:

```sh
g++ -O3 -std=c++17 code/verify_upper_155.cpp -o verify_upper_155
./verify_upper_155
```

The separately implemented full check:

```sh
g++ -O3 -std=c++17 code/verify_centroid155_independent.cpp -o verify_independent
./verify_independent
```

Both complete checks cover all 125 cases and produce:

| Quantity | Value |
| --- | ---: |
| Nodes | 20,401,569 |
| Accepted proof leaves | 10,195,203 |
| Depth-infeasible leaves | 5,644 |
| Maximum depth | 30 |
| Unresolved leaves | 0 |

Every per-case node count agrees. The primary reference run took about eight minutes under concurrent workloads; runtime is machine dependent.

The optional pair of command-line arguments selects a half-open range of cases, for example `31 32` checks only case 31. A partial check does not establish the whole finite theorem. The independent logs cover ranges `[0,63)` and `[63,125)`; their union is verified in the recorded summary and by the constants checker.

For arbitrary-precision arithmetic, install GMP development headers and libraries and compile:

```sh
g++ -O3 -std=c++17 -DUSE_GMP code/verify_centroid155_independent.cpp -lgmpxx -lgmp -o verify_gmp
./verify_gmp 31 32
```

The recorded GMP check covers case 31 and exactly matches the native result: 69,691 nodes, 34,814 proof leaves, 32 empty leaves, depth 25. The two complete 125-case runs used exact native 128-bit arithmetic with proved overflow bounds. A complete GMP run was not performed.

## Compile the paper

A normal TeX Live or MiKTeX installation with standard mathematics packages and Latin Modern fonts is sufficient:

```sh
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_contact_refinement.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_contact_refinement.tex
```

Run these commands from this directory so the supplied figure PDFs are found. No external bibliography processor is needed. A third pass may be required if the contents page changes.

Regenerating figures is optional and requires NumPy and Matplotlib:

```sh
python3 code/make_figures.py
```

## Proof status

This is a computer-assisted mathematical proof. The paper proves the continuous geometric reductions, the exact interval algorithm checks all real configurations in its stated domain, and a separately implemented checker verifies the same finite calculation. The work is not a proof-assistant formalization. It improves the supplied upper bound and leaves the exact value of v_* unresolved.
