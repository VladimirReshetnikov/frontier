# Checking the four-dimensional bounds

[Paper guide](../README.md) · [LaTeX](../enclosing_simplices_R4.tex) · [Lean build and theorem guide](../../Lean/README.md)

## Proofs in Lean

From the [Lean project](../../Lean/README.md), run `lake build`. The prism and cone laws in [SimplexRatios](../../Lean/EnclosingTetrahedron/SimplexRatios.lean) concern actual enclosing volumes. [SimplexHull](../../Lean/EnclosingTetrahedron/SimplexHull.lean) proves the convex hull interpretation.

[CommonSections](../../Lean/EnclosingTetrahedron/CommonSections.lean) checks the four polynomial expansions and sums the row bounds for Section 4. [FiveSections](../../Lean/EnclosingTetrahedron/FiveSections.lean) proves the exact optimum in Section 5. Their `Data` structures list the inputs. Deriving these inputs for convex bodies and using mixed-volume monotonicity are paper arguments.

## External integer check for central symmetry

Build [verify_certificates_R4.cpp](verify_certificates_R4.cpp) here with GCC supporting signed 128-bit integers. Run the executable and compare with [certificate_output.txt](certificate_output.txt).

```sh
g++ -std=c++17 -O2 -Wall -Wextra -Werror -ftrapv verify_certificates_R4.cpp -o verify4
./verify4
```

Part 1 brackets selected constants of the continuous family (including κ = 1/19) and the equal-volume estimate. The stronger rational estimate in Section 4 uses κ = 33/625 and is checked in Lean.

Part 2 recomputes the subdivision for Section 6. Of 6,305 tree nodes, 560 are pruned as infeasible and 2,593 are certified leaves. Together with the geometric reduction this gives H₂ ≥ 247/25, hence a ratio at most 6400/247. This calculation is external to Lean. It requires no stored tree.

## Numerical examples

Run the following with Python, NumPy and SciPy, with assertions enabled.

```sh
python verify_gap_examples.py
python verify_identities_and_benchmarks.py
```

- [Gap and arc examples](verify_gap_examples.py) compare the mixed volume from a polynomial fit with an integral over the linear pieces of the thirty support functions. The test polytope exercises changes of slope. Its frame need not minimize enclosing volume.
- [Sections and benchmarks](verify_identities_and_benchmarks.py) samples the scalar inequalities and tests determinants, energy estimates and numerical optimizations for a tetrahedral prism and a cube pyramid. The optimizations can vary by platform.

The Python results are consistency checks. They do not enter any proof.
