# An Enclosing Tetrahedron Bound Below Eight

**Paired excursions, contracted contacts, and weighted corner sums**  
Research paper prepared for Vladimir Reshetnikov, 10 December 2026.

## Result

Let `m(K)` be the minimum volume of a tetrahedron containing a three-dimensional
convex body `K`, and let `v_* = sup_K m(K)/vol(K)`. The paper proves the
computer-assisted bound

```
9/2 <= v_* <= 9*(100/149)^(1/3)
             = 7.87977384840606942859840127486236473758...
             < 8.
```

The strongest supplied report had upper endpoint `27000/3281`, approximately
8.229198415117342. The new upper endpoint is smaller by approximately
0.349424566711273. The interval width above the unchanged lower endpoint 4.5
decreases by approximately 9.3699644753 percent.

This is a proof using continuous geometric arguments and exact integer
verification of a finite subdivision. It has not been formalized in a
proof-assistant kernel. The improvement is relative to the three supplied
reports; exhaustive bibliographic priority is not claimed. The exact value of
the universal constant remains open in this work.

## Files

| File | Purpose |
| --- | --- |
| `tetrahedral_below_eight.pdf` | Complete 17-page paper. |
| `tetrahedral_below_eight.tex` | Complete LaTeX source, with an inline bibliography. |
| `verify_paircap149.py` | Independent arbitrary-precision integer verifier; Python standard library only. |
| `verify_paircap149.cpp` | Direct integer verifier using signed 128-bit products. |
| `verification_paircap149_python.txt` | Successful complete Python execution log. |
| `verification_paircap149_cpp.txt` | Successful complete C++ execution log. |
| `PROOF_AUDIT.md` | Audit of the geometry, weighted reduction, interval proof, and limitation. |
| `INDEPENDENT_AUDIT.md` | Separate audit of the implementations and their algebraic agreement. |
| `SOURCES.md` | Input-report identification, archive hashes, and primary literature. |
| `figures/contact_contraction.pdf` | Vector figure used by the paper. |
| `figures/contact_contraction.png` | Raster preview of the same figure. |
| `make_figure.py` | Optional figure regeneration script; requires NumPy and Matplotlib. |
| `SHA256SUMS` | Checksums of the delivered files, excluding this checksum file. |

The paper and both verifiers are self-contained relative to the standard
mixed-volume facts cited in the bibliography. The original report archives are
not needed to run either verifier or build the paper. There is no external
binary certificate or numerical optimizer.

## Reproduce the exact verification

From the extracted directory, run:

```sh
python3 verify_paircap149.py
```

Use a normal Python 3 invocation, without `-O`. The program rejects execution
with assertions disabled. Every proof comparison uses arbitrary-precision
integers. The final decimal display and elapsed time are informational only.

For the second implementation, use a GCC or Clang compiler supporting
`__int128_t`:

```sh
g++ -O3 -std=c++17 verify_paircap149.cpp -o verify_paircap149
./verify_paircap149
```

Both programs reconstruct and check the entire subdivision. Expected proof
statistics are:

```
Threshold theta: 149/100
Endpoint denominator: 2^24
Nodes: 104697 Proof leaves: 52312 Empty leaves: 37
Maximum subdivision depth: 25
Upper bound: 9*(100/149)^(1/3)
ALL EXACT CHECKS PASSED
```

There are 52,348 internal nodes, 52,349 terminal nodes, and no unresolved leaves.
The reference logs record 36.316 seconds for Python and 1.305 seconds for C++;
runtime depends on the machine. A depth or endpoint-resolution limit causes
failure, never acceptance.

The Python program groups the weighted polynomial by its fourth row; the C++
program evaluates the four weighted directed-cycle sums directly. Their
identical traversal counts are a cross-check. Mathematical correctness also
requires the geometric and interval arguments given in the paper and audits.

## Build the PDF

The included figure is already generated. From this directory, either use
Tectonic:

```sh
tectonic -X compile --keep-logs tetrahedral_below_eight.tex
```

or a complete LaTeX installation:

```sh
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_below_eight.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_below_eight.tex
```

The source uses standard mathematical packages, Latin Modern fonts, Microtype,
Hyperref, and Graphicx. No shell escape, bibliography program, or external data
download is needed by the source itself. Tectonic may obtain missing TeX
packages on its first build.

To regenerate the optional figure:

```sh
python3 make_figure.py
```

## Proof roadmap

1. Normalize a minimum enclosing tetrahedron so that its facet-centroid
   tetrahedron `P` lies inside `K`, with `m(K)=27 vol(P)`.
2. Prove the mixed-area grouping theorem, the paired-excursion inequality, and
   the cubic corner-simplex inequality.
3. Contract four opposite contact points toward four facet centroids of `P`.
   The selected points stay in `K`, and their designated depths sum to exactly
   two. They need not remain support contacts of all of `K`.
4. Under a hypothetical violation of the claimed volume bound, combine paired
   lower coordinate bounds with one-point corner upper bounds. The four shifted
   rows belong to explicit planar polygons whose coordinates sum to three.
5. Weight the four all-contact corner values by `(1-a_i)_+`. For fixed depths
   the weighted polynomial is affine in each entire row separately, so its
   minimum occurs at a tuple of row-polygon vertices.
6. Enumerate the twelve endpoint descriptions for each row vertex. Only three
   real depth variables remain. Outward-rounded rational intervals prove the
   required weighted inequality everywhere on their continuous domain.
7. A geometric counterexample would make every corner strictly below
   `theta=149/100`, contradicting the verified weighted inequality.

The endpoint denominator specifies interval endpoints, not a grid on which the
unknown real parameters are assumed to lie. Lower representative rows used by
the programs need not themselves be feasible; they bound every actual vertex
coordinatewise, and the polynomial has nonnegative coefficients.

## Further direction and scope

The paper exhibits a feasible algebraic configuration showing that this
particular row-polygon relaxation cannot prove a threshold above `3/2`. The
full complementary-pair inequality from the newest supplied report rejects
that configuration. Retaining the complementary-pair products is therefore a
concrete route to another improvement. The displayed configuration is not
claimed to be an extremal convex body.

The included audits are independent checks performed within this research
session. They are not external peer review or proof-assistant certification.

