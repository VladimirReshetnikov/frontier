# Adaptive tilts and the volume of enclosing tetrahedra

Research manuscript dated 12 December 2026. The upper bounds on minimum enclosing volume divided by body volume are 450/91 for centrally symmetric bodies and 27/5 for arbitrary three-dimensional convex bodies. The cube gives 9/2 in both classes. The results are computer-assisted and do not settle sharpness.

The paper includes the geometric reductions, the covering arguments, and the inputs used for all computations. It incorporates material from the supplied signed-projections report with attribution. The four-cycle result in Section 13 is separate from the computer-assisted proof.

## Paper

Open `tetrahedral_adaptive_tilts.pdf` or compile the self-contained `.tex` file with pdfLaTeX three times. The source includes the bibliography and all figures. The reference compilation used TeX Live with Latin Modern, TikZ, the AMS packages, mathtools, microtype, geometry, booktabs, fancyhdr, titlesec and hyperref.

## Verification

Use Python 3 with the standard library and GNU C++17 with OpenMP on x86-64 Linux. The shell script enables overflow and shift diagnostics. Keep assertions enabled. From the extracted project directory run

```sh
cd verification
python3 symcheck.py
sh run.sh 9
python3 examples.py
sh run.sh 9 34
```

The first argument to the shell script is the thread count. The optional final run uses 34 fractional bits in place of the default 32. Each invocation runs both general passes in order. Each must print PASS twice. The higher-precision run checks sensitivity to rounding and uses the same mathematical reduction.

* `symcheck.py` implements the rational 3-variable proof in Section 8. The reference run has 271 splits and 272 terminal boxes.
* `verify.cpp` implements the five-dimensional shape traversal, including affine enclosures, partitions, the exterior tests and the integer validation of proposed multipliers.
* `direct.hpp` implements the local method of Sections 9 and 10. It is included by `verify.cpp` and requires no separate compilation.
* `examples.py` checks the worked examples and scalar comparisons. These supplementary checks are independent of the two covering programs and are not used to infer universal validity by sampling.
* `symmetric.txt`, `general.txt`, `general34.txt` and `examples.txt` are the respective reference outputs. The C++ traversal emits progress on standard error. Floating-point proposals can change the box counts across platforms.

The arithmetic and the two completed runs are described in Appendices A and B. The mathematical argument and implementation have not been formally verified in a proof assistant.

## Integrity

From the extracted project directory run `sha256sum -c SHA256SUMS` to check all other files.
