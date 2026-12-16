# Independent verification of the final threshold 31/20

The standalone file `code/verify_centroid155_independent.cpp` was written independently from the primary implementation, from the stated interval and row-polytope argument. It uses direct directed-cycle formulas, an active mask of candidate weights, and independent interval routines. Every proof decision is integral. The elapsed-time display alone uses floating point.

## Completed full verification

All 125 cases of the five-rectangle complementary-pair cover passed. The run was split into the disjoint case ranges 0–62 and 63–124; their logged case numbers cover 0–124 exactly once. Each case satisfies the binary-tree identity `nodes = 2*(proof_leaves + empty_leaves) - 1`.

| Quantity | Exact total |
| --- | ---: |
| Target | 31/20 |
| Endpoint denominator | 16,777,216 = 2^24 |
| Cover patterns | 125 |
| All nodes | 20,401,569 |
| Proof leaves | 10,195,203 |
| Empty leaves | 5,644 |
| Maximum subdivision depth | 30 |

The resulting forest identity is

`20,401,569 = 2*(10,195,203 + 5,644) - 125`.

Every one of the 125 per-case node counts agrees exactly with the separately implemented primary checker. The comparison is recorded in `verification/independent_summary.json`; counts are outputs, never inputs to the proof decisions.

## Arithmetic scope

Native execution uses unsigned 128-bit integers for polynomial evaluations and signed 64-bit integers for interval endpoints. There is no wraparound: every retained coordinate is at most 3Q, each base weight at most 2Q, each weighted corner at most 108Q^4, their sum at most 432Q^4, and the largest comparison expression is at most 19,440Q^4 < 2^111. All endpoint arithmetic is smaller than 2^63. The source pins Q=2^24 and requires a 64-bit `long`.

The same independently written checker also supports GMP arbitrary-precision integers. A completed GMP rerun of case 31 produced exactly the native result: 69,691 nodes, 34,814 proof leaves, 32 empty leaves, and maximum depth 25. Full arbitrary-precision replay of all 125 cases is available but was not performed; no such claim is made.

## Reproduction

For the full independent run:

```sh
g++ -std=c++17 -O3 code/verify_centroid155_independent.cpp -o verify_centroid155_independent
./verify_centroid155_independent
```

For the completed arbitrary-precision checkpoint, with GMP development headers and libraries installed:

```sh
g++ -std=c++17 -O3 -DUSE_GMP code/verify_centroid155_independent.cpp -lgmpxx -lgmp -o verify_centroid155_arbitrary
./verify_centroid155_arbitrary 31 32
```

The optional two arguments specify a half-open range of cover-case indices. Without arguments all 125 cases are verified. Any unresolved depth box, exhausted endpoint resolution, invalid cover, or failed tree identity terminates with an error. Proof leaves require one and the same nonnegative weight choice to pass every retained row-vertex tuple on that box.

## Geometric audit

The product-maximizing-point lemma, coupled diagonal-deficit depth gap, and strengthened centroid-interpolation bounds were independently checked mathematically. In particular, the normalized body is used only to supply points inside the original K. Minimum-enclosure claims remain attached to K throughout. The stronger off-diagonal upper cap is obtained using an alternative point with the same designated minimum coordinate, and the depth cap follows by summing these upper caps.

The attached weighted-cycle report's original threshold-3/2 verifier also passed: 60 symmetry classes, 1,974 nodes, 1,827 nonnegative Bernstein leaves, and maximum depth eight. Its proof is superseded numerically, not refuted.

## Auxiliary exact result

`verify_latin_ceiling.py` proves a limitation of several explicitly stated relaxed competitor families using arithmetic in Q(sqrt(10)). It checks all real contact-to-vertex interpolation parameters with 45 tensor-Bernstein nodes and 36 leaves, all 65 partitions of the six full arc sums, and all real complementary-pair weights. The common ceiling is (74+16 sqrt(10))/81. The volume-defect estimate excludes this same configuration, so it is not a counterexample to the geometric theorem.
