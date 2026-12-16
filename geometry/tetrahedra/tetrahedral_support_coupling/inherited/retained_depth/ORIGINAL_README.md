# Retained Depth and Defect Certificates for Tetrahedral Enclosures

Research report prepared for Vladimir Reshetnikov, 10 December 2026.

## Result

The paper proves the computer-assisted bound

    9/2 <= v_* <= cube_root(450) = 7.663094323935531...

where v_* is the least universal ratio between the volume of an enclosing
tetrahedron and the volume of a three-dimensional convex body. Equivalently,
the upper bound is 9*(50/81)^(1/3).

The stronger supplied report has endpoint 9*(20/31)^(1/3), approximately
7.776758455157885. The new endpoint reduces that interval's width above 9/2
by 3.46879798367309%. The sharp constant is not determined.

The analytic innovation is to retain a positive opposite-depth surplus in
the contact normalization. The finite proof also combines corner inequalities
with a direct volume estimate from selected pair defects. The complete
geometric argument and finite-verification logic are in the paper.

## Main files

- `tetrahedral_retained_depth.pdf`: the complete paper.
- `tetrahedral_retained_depth.tex`: its LaTeX source.
- `latin_obstruction.tex`: the included exact example explaining a limitation
  of the simpler contact relaxation.
- `verification_table.tex`: the included completed execution record.
- `figures/`: vector figures used by the paper.
- `code/`: exact verifiers, constant and record checks, and figure generators.
- `verification/`: complete logs, summaries, and source audits.
- `SOURCES.md`: supplied-report provenance and primary literature.
- `SHA256SUMS.txt`: hashes of the delivered files.

## Reproduce the main proof

A C++17 compiler supporting signed 128-bit integers is required for the
primary checker. GCC or Clang on a typical 64-bit platform suffices. The
primary source fixes theta=81/50, total depth D=16939/8192, and scale Q=2^22.
No solver or floating-point optimizer is required.

The recorded primary runs used the parameterized source with these exact
constants. The final entry point freezes those constants and adds compile-time
checks. Both sources are included, and the record checker confirms byte-identical
proof-engine functions. Selected cases were also rerun from the frozen source.

From this directory:

```bash
mkdir -p build
g++ -O3 -std=c++17 code/verify_162.cpp -o build/verify_162
build/verify_162
```

Do not add `-DNDEBUG`: retain the exact assertions.

The optional arguments select the first and one-past-last cap-case indices.
The following three ranges together cover the full proof and may be run in
parallel:

```bash
build/verify_162 0 42
build/verify_162 42 84
build/verify_162 84 125
```

Every case from 0 through 124 must pass. A successful partial range alone
does not prove the universal bound. The included execution summaries check
that the recorded ranges cover every case and satisfy the tree identities.
Runtime depends on hardware and concurrent load; each saved log records
the actual elapsed time of that run.

## Independent verifier

The independent implementation uses Q=2^20, two-dimensional half-plane
intersections for row vertices, fixed rational mixing weights, fixed-point
depth contraction, and an independently expanded affine depth objective.
Its search tree and node counts differ from the primary implementation.

```bash
g++ -O3 -std=c++17 code/verify_chambers_independent.cpp -o build/verify_independent
build/verify_independent
```

The same case-range arguments are accepted. The supplied logs record a
complete independent traversal. To use arbitrary-precision integer
polynomial arithmetic, install the GMP development libraries and compile:

```bash
g++ -O3 -std=c++17 -DUSE_GMP code/verify_chambers_independent.cpp -lgmpxx -lgmp -o build/verify_independent_gmp
build/verify_independent_gmp 31 32
```

The delivered arbitrary-precision log checks case 31 and agrees exactly with
the independent native traversal for that case. Running this GMP executable
without arguments checks all 125 cases. This archive does not claim that a
full main-threshold GMP traversal was executed.

## Intermediate retained-depth bound

The simpler checker uses no row-minimum chambers and no defect terms. At
theta=159/100 and D=265/128 it proves

    v_* <= 9*(100/159)^(1/3) = 7.710989906883481...

```bash
g++ -O3 -std=c++17 code/verify_intermediate.cpp -o build/verify_intermediate
build/verify_intermediate
```

Its full recorded traversal has 2,642,103 nodes. This isolates the gain from
retaining the analytic depth gap before the defect refinement is added.

## Check constants, coverage, and file integrity

The record checker uses only Python's standard library and rational/integer
arithmetic:

```bash
python3 code/check_constants_and_records.py
python3 code/check_depth_gap.py
python3 code/check_display_constants.py
sha256sum -c SHA256SUMS.txt
```

The first script checks the depth-gap and volume ceilings, exact excursion
caps, a signed-128 arithmetic bound, complete independent case coverage,
tree identities, and agreement of the arbitrary-precision case. The
companion summaries retain the primary coverage and source-equivalence
record as well.

## Build the paper

The supplied PDF was built with Tectonic. All included TeX and figure files
should remain in their relative locations.

```bash
tectonic tetrahedral_retained_depth.tex
```

With a standard TeX Live installation, the usual alternative is:

```bash
latexmk -pdf -interaction=nonstopmode -halt-on-error tetrahedral_retained_depth.tex
```

The figure generators require Python, NumPy, and Matplotlib:

```bash
python3 code/make_figures.py
python3 code/make_chamber_figure.py
```

Figures are explanatory. Their floating-point drawing calculations are not
inputs to any proof decision.

## Scope of verification

This is a computer-assisted proof with separately reviewed geometric
reductions and exact exhaustive finite checks. It is not a Lean or Rocq
kernel formalization. The sources include explicit overflow estimates and
an independently written checker. The endpoint improves the two supplied
reports; the paper does not claim an exhaustive worldwide priority search
or a resolution of the conjectured sharp value 9/2.
