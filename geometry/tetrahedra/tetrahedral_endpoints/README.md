# Endpoint inequalities for the volume of enclosing tetrahedra

The PDF and LaTeX source give the geometric proofs, a finite verification of the general volume bound, and a separate calculation of the exact minimum for the intersection of a cube and an octahedron. All diagrams are embedded in the LaTeX source.

| Class | Upper bound in the projected-area report | Upper bound here |
| --- | ---: | ---: |
| Centrally symmetric convex bodies | 5.55136181… | 1350/271 = 4.98154981… |
| All convex bodies | 2700/467 = 5.78158458… | 75/13 = 5.76923076… |

The symmetric bound in Sections 6 and 7 is analytic. The unrestricted bound is computer-assisted. The cube gives the lower bound 9/2 for both suprema. The extremal problem remains open in this work.

## Rebuild the paper

Run the following commands in the extracted project directory with a TeX Live installation that includes the Latin Modern fonts, TikZ, microtype, mathtools, titlesec and the AMS packages.

```sh
pdflatex -halt-on-error tetrahedral_endpoints.tex
pdflatex -halt-on-error tetrahedral_endpoints.tex
```

The bibliography and the numerical tables are part of the source. Compiling the paper does not rerun any verification.

## Reproduce the checks

Use Python 3.10 or later with assertions enabled and GNU C++17 with OpenMP, 128-bit integer support and the sanitizers in the supplied script. The reference build used GCC 14.2 on x86-64 Linux. The verification commands need no network access, commercial solver or Python dependencies outside the standard library.

```sh
cd verification
python3 truncation.py
python3 checks.py
python3 example.py
sh run.sh 9
```

- **Exact example.** The truncation checker enumerates the signed coordinate permutations of the normal cones, constructs all minimal positive dependences and checks homogeneous cubic inequalities on both parameter intervals. It prints two PASS lines.
- **Diagnostics.** The checks script tests rational identities and finite examples. The example script temporarily instruments a copy of the C++ code to print the scale calculation for the worked box. The final line `Test 8` denotes a successful projected-area exclusion. These two scripts are supplementary.
- **General theorem.** The shell command builds the C++ verifier from `verify.cpp` and `area.hpp` and runs both traversals. The final argument is the OpenMP thread count. Keep assertions, overflow checks and all other compiler flags enabled. Both passes must finish with PASS. This is the expensive calculation. The reference run took about 45 minutes with nine threads. Subtrees near the identity are processed first, so completion percentages from the queue are a poor estimate of elapsed work. Progress reports go to standard error. Floating-point proposals are checked by integer inequalities, and box counts can vary with the build.

Reference outputs are in the corresponding text files in `verification`. The sources and verification logs are included for inspection. None of the arguments has been formalized in a proof assistant.

## Provenance and integrity

The projection preliminaries, parts of the arithmetic discussion, the C++ framework and portions of the diagnostics adapt the supplied report *Projected areas and the volume of enclosing tetrahedra*. The last section studies the model family and contact hull from the supplied report *Tilted reflected-star inequalities, mixed-volume ceilings, and a bound of 360/61 for enclosing tetrahedra*. Both manuscripts are identified in the bibliography. The new computations run independently of their reported verification counts and require no files from either original archive.

Run `sha256sum -c SHA256SUMS` from this directory before modifying or rebuilding any files to check the extracted package.
