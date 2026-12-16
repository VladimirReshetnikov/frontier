# Reflected-face mixed-volume budgets for minimum enclosing tetrahedra

**Result:** for every three-dimensional convex body K, its minimum enclosing tetrahedron has volume at most `9*(200/319)^(1/3) * vol(K)`. Thus `4.5 <= v_* <= 7.702924011972830...`. This improves the strongest input report's endpoint `9*(20/31)^(1/3) = 7.776758455157885...` by approximately 0.073834443185 (2.253277% of the remaining interval width). The intermediate uniform-budget result is `9*(200/317)^(1/3) = 7.719089692152418...`.

## Contents

- `tetrahedral_reflected_budget.tex`, `results.tex`, `tetrahedral_reflected_budget.pdf`: complete self-contained mathematical paper and its source.
- `code/verify_uniform.cpp`: exact integer verifier for the intermediate threshold 317/200.
- `code/verify_faces.cpp`: exact integer verifier for the main threshold 319/200.
- `code/verify_constants.py`: exact rational constants, rectangle cover and completed-record checks. Uses Python's standard library only.
- `verification/`: complete per-case records of both actual successful runs, and the constants-check output.
- `PROOF_AUDIT.md`, `SOURCES.md`, `SHA256SUMS.txt`: proof status, provenance and hashes.

## Reproduce the proof

Run from the extracted directory using Python 3 and a C++17 compiler with signed `__int128_t` (e.g., GCC or Clang):

```sh
python3 code/verify_constants.py
g++ -O3 -std=c++17 code/verify_uniform.cpp -o verify_uniform
g++ -O3 -std=c++17 code/verify_faces.cpp -o verify_faces
./verify_uniform > uniform_replay.txt
./verify_faces > faces_replay.txt
```

The two executables run all cases by default. An optional pair of integer arguments `begin end` selects a half-open range; use only `0 <= begin < end <= 729`. The recorded runs used `[0,146)`, `[146,292)`, `[292,438)`, `[438,584)`, `[584,729)` concurrently, with no overlap. Output columns: case index, nodes, polygon-proof leaves, depth-infeasible leaves, maximum depth. A failed case exits nonzero. A partial range is not a proof of the full alternative. Both completed forests have 729 cases. Main forest: 7,715,605 nodes, 3,845,346 proof leaves, 12,821 empty leaves, maximum depth 30. Intermediate forest: 4,525,299 nodes, 2,251,472 proof leaves, 11,542 empty leaves, maximum depth 27. The log checker validates both entire recorded forests; it does not replace rerunning their acceptance predicates.

The proof is over real depth and contact coordinates, with outward integer interval arithmetic, not a sampling of convex bodies. No previous report's numerical certificate is a premise. Runtime varies with hardware. The code in the archive is the exact source used for the recorded computations, apart from explanatory comments (if added). The full run of the intermediate theorem is not an independent implementation of the stronger theorem.

## Compile

```sh
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_reflected_budget.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_reflected_budget.tex
```

Keep `results.tex` in the same directory. No external figures or bibliography processors are necessary.

The exact optimal value is unresolved. The proof is computer-assisted, not formalized in Lean/Rocq; no global bibliographic priority claim is made.
