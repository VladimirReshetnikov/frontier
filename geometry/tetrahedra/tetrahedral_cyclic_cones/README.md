# Cyclic Edge-Cones, Farkas-Conical 3D Lifting, and Sharper Enclosing Tetrahedron Bounds

This archive contains the manuscript (`tetrahedral_cyclic_cones.tex` and compiled `tetrahedral_cyclic_cones.pdf`) together with deterministic, self-contained C++17 (`__int128` with overflow/UB sanitizers) and exact-rational Python (`fractions.Fraction`) verification programs for the finite parts of the proofs.

## Certified Quantitative Results (`H = 27|K|/m(K) >= H_P`)

1. **Unrestricted Global Bound (Theorem 5.3)**:
   - `H(K) >= H_P(K) >= 2764885219 / 536870912 = 22119081752 / 2^32 = 5.1500000413507223...`
   - `v_3 <= 14495514624 / 2764885219 = 5.242718404506758658...`
   - Certified via the `230 * 2^-32` parallelogram-law reserve in `B0_aff` (Lemma 5.1) and the `104 * delta` cubic partition bound (`verification/partitions_104.cpp`, `verification/constants_check.py`).
2. **Balanced Edge-Cone Hierarchy, triangle area correction & 3D Conical Lifting (Theorems 3.2 & 4.1, Corollaries 3.3 & 4.2)**:
   - Closed-form determinant proofs and exact rational certificates (`verification/cyclic_cones_check.py`) for directed 3-cycles, directed 4-cycles, opposite 2-edge matchings, two-ray opposite chords, centroid-augmented spanning trees, a two-sided area correction ruling out the three-edge data of [*Four Sections*, Section 9](../tetrahedral_four_sections_2026-12-15/tetrahedral_four_sections.pdf#page=11) in any minimum frame, universal opposite-simplex triangle bound `T_y(k) >= 3*(2^(1/3) - 1)`, and chiral 3D conical sublinearity lifting outside `E_2^4`.
3. **Widened Large-`A` Sub-5 Threshold (Theorem 6.2)**:
   - `H_P(K) >= 5.40001` (`m(K)/|K| <= 2700000 / 540001 < 5`) for all `A >= 19199 / 5000 = 3.8398` (`nu <= 15000 / 19199`), certified across `38,159` 4-state patterns by `verification/far_4state.cpp`.
4. **Sharpened Near-Equal Stability (Theorem 7.1)**:
   - `H(K) > 5.4` (`m(K)/|K| < 5`) for `1 - nu <= 9 / 1250000 = 7.2 * 10^-6`, certified by `verification/skew.py` and `verification/constants_check.py`.
5. **Positive-Cone Contact Decomposition, Zero-Skew Reflection & Scale-Split Sub-5 Neighborhoods of `M = I_3` (Theorems 7.2 & 7.3)**:
   - `H_P(K) >= 5.41` (`m(K)/|K| <= 2700 / 541 < 5`) across `0 <= B <= 3/64` for `alpha/s <= rho_cap(B)`, certified by `verification/tiers_cap.cpp`.

## Reproducing All Verification Checks

Requires `g++` (C++17 with `__int128`) and `python3` (3.9+, run without `-O` so assertions remain active):

```bash
bash verification/run_checks.sh
```

To replay the 65,555-leaf first-pass shape traversal directly:

```bash
bash verification/first.sh 2
```

The log in `verification/checks.txt` retains the original computation records for steps 2 and 4–6. Steps 1 and 3 were rerun with conservative decimal displays. Step 3 checks the cubic root interval and the area correction in Corollary 3.3(a) by rational arithmetic. The geometric argument there proves why that correction applies to the three witnesses.
