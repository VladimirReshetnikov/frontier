# Tighter bounds for tetrahedral enclosure

Start with **tetrahedral_margins.pdf**. The corresponding LaTeX source, including the diagrams and references, is **tetrahedral_margins.tex**.

For an arbitrary three-dimensional convex body of unit volume the paper lowers the upper bound on the least enclosing volume from 540/103 to 115964116992/22119081749. The difference is 94284/2278265420147. The unrestricted result uses the previously completed computation described below. Whether the universal ratio is below five remains open here.

## Guide to the paper

- Sections 2–4 explain the improvement for arbitrary bodies. By retaining the correlation between two affine factors one gains 174 units of the binary grid over the rounded target of the earlier verification.
- Section 5 treats the case where the cube root of the ratio of the opposite enclosure volume to the minimum volume is at least 1.28. Section 6 gives 450/91 when these volumes coincide, plus a quantitative estimate near equality.
- Sections 7–8 give bounds for a second inscribed tetrahedron and restrictions on the directions of a second nearly minimal enclosure.

## Verification

Run the following commands from the directory containing this file. Use Python 3.10 or later, a Linux shell, GNU C++17 with signed 128-bit arithmetic, the sanitizer runtime and OpenMP. Keep assertions enabled.

```sh
sha256sum -c SHA256SUMS
sh verification/run_checks.sh > checks.local 2>&1
diff -u verification/checks.txt checks.local
sh verification/first.sh 7 > first.local
diff -u verification/first.txt first.local
```

The first script runs all new checks. The second replays the first pass of the original 32-fractional-bit computation. The number 7 sets the thread count. The original program sends progress notices to the terminal. A successful run should end with PASS. The compiler and hardware may affect search choices.

| File in verification | Function |
| --- | --- |
| constants.py | Exact scalar comparisons for the transfer, stability and separation arguments |
| partitions.cpp | Integer bounds on all 65 partitions over 8,995 terminal boxes |
| far_check.py | Large opposite enclosure, including all 2,253 patterns |
| skew.py and skew.txt | Rational verification for equal and nearly equal opposite enclosures, 137 terminal boxes |
| tiers.cpp | Five local estimates from signed projections |
| checks.txt and first.txt | Output of the new checks and the inherited first pass |

## Dependence on the earlier calculation

The directory inherited contains the unmodified verify.cpp, direct.hpp, run.sh and general.txt from the supplied four-section archive. Its reference subdirectory contains the earlier paper and source. The file general.txt is the earlier run record. We reproduced the first pass and ran the new verifications. The 19,082,485-leaf second pass is used as reported in the supplied paper. It was not rerun in full for this work.

For a full replay, which requires substantially more computation, use

```sh
sh inherited/run.sh 7 32 > full.local
diff -u inherited/general.txt full.local
```

Check both PASS messages and maximum depths of at most 36 and 74 respectively. The transfer relies on the depth bounds and the particular arithmetic with 32 fractional bits. The optional 34-bit mode of the original code has different rounding constants.

## Typesetting

Run Tectonic on tetrahedral_margins.tex, or use a TeX Live installation with Latin Modern, AMS-LaTeX, geometry, microtype, booktabs, fancyhdr, TikZ and hyperref.

```sh
tectonic tetrahedral_margins.tex
```

Alternatively run pdflatex three times on the same source. Check the supplied file hashes before rebuilding, since the new PDF can differ in metadata, fonts or pagination.
