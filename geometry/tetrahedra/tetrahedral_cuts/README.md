# Directed cuts and contact heights for enclosing tetrahedra

Research manuscript and verification sources, 12 December 2026.

For a three-dimensional convex body K, let m(K) be the least volume of a tetrahedron containing K. The bounds use the volume ratio itself.

| Class | Bound in the supplied Cycles manuscript | Bound here |
| --- | ---: | ---: |
| Centrally symmetric | 300/61 | 54000/10997 |
| Arbitrary | 16/3 | 90/17 |

The cube gives 9/2 in both problems. The sharp constants remain undetermined. When a centrally symmetric body has six equal projected excesses in a minimizing frame, Proposition 16 gives 3375/688 by a separate argument with seven scalar intervals. Proposition 23 gives an analytic bound as a function of the scale of a reflected copy of the facet-centroid tetrahedron that fits inside the body. At scale one the upper bound is below 5.222741.

## Reading the paper

Start with Sections 1 and 2 for the theorem and proof strategies. Sections 3–5 give the normalization and projection inequalities used in both proofs. Sections 6–11 address central symmetry. Sections 12–16 handle general bodies. Sections 17 and 18 quantify limitations and discuss the ProveIt catalogs. Appendices A–C describe arithmetic, verification and reproducibility.

The paper and programs adapt the geometry, examples and code of the supplied manuscript *Cycles of supporting planes and the volume of enclosing tetrahedra*. The new numerical conclusions use fresh traversals. Neither the prior run logs nor any recent catalog claim is a premise.

## Build the PDF

Use a recent TeX Live installation with pdfLaTeX, Latin Modern, the AMS packages, mathtools, microtype, geometry, booktabs, fancyhdr, titlesec, TikZ and hyperref. No external figure or bibliography files are needed. From the extracted directory run

```sh
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_cuts.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_cuts.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_cuts.tex
```

## Recompute the proof

The reference platform uses GNU C++17 with GCC 14.2, GNU OpenMP and Python 3 on x86-64 Linux. The programs use signed 128-bit intermediate arithmetic. The shell scripts require a POSIX shell, mktemp and the GCC sanitizer runtime. Do not disable assertions, signed-overflow checks or shift checks. Keep the supplied compile flags. No additional packages, network access or data downloads are required.

```sh
cd verification
sh check.sh 7
```

The numeric argument selects the number of OpenMP threads. The checks are CPU intensive and may take tens of minutes or longer. Progress for the two recursive programs is printed on standard error. The work in successive subtrees can vary greatly. A successful run exits with status zero and prints four PASS lines, one for the examples, one for the symmetric calculation, and two for the general calculation.

The following commands can also be run separately in the verification directory.

| Command | Role | Reference output |
| --- | --- | --- |
| `python3 examples.py` | Enumerate directed graphs and check rational examples and the equal-excess proof | `examples.txt` |
| `sh sym.sh 7` | Cover six symmetric parameters on a grid with 34 fractional bits | `symmetric.txt` |
| `sh run.sh 7` | Cover five shape parameters in two passes on a grid with 32 fractional bits | `general.txt` |

The first general pass proves an intermediate inequality used by the second. Both must succeed. The general grid rounds the target 51/10 upward, so success proves a slightly stronger lower bound for the normalized volume. The symmetric program prints each reason by its numeric index. The first line, index 0, counts bisections. Indices 1 through 10 follow the ten rows of the first-exclusion table in Section 11, in order.

The archive contains the code for a recomputable computer-assisted proof. The text files record reference counts. Floating-point arithmetic helps choose parameters, starting values and linear-program multipliers. The exclusions use integer checks, including directed enclosures. Compiler differences can affect the choices and counts. Any unresolved box, failed assertion, sanitizer diagnostic or incomplete run invalidates that run. There is no proof-assistant formalization.

## Integrity

Before rebuilding, run the following command from the extracted project directory to check all distributed files other than the checksum manifest itself.

```sh
sha256sum -c SHA256SUMS
```

## Optional research experiment

The larger symmetric target 5/2, corresponding to an upper bound of 54/11, is **unverified**. It is not used in the paper's theorem or in check.sh. The optional script `sh experiment.sh 7` in the verification directory reproduces the more expensive attempted traversal with this change alone. The trial reached 12,000 completed subtrees out of 12,056. This count is not a bound on the work remaining. A few subtrees can dominate the computation. Only a successful traversal of the entire tree with all checks enabled can establish that target.
