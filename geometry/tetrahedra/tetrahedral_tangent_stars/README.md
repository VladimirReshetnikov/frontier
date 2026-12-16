# Tangent-weighted stars and the bound 25/4 for enclosing tetrahedra

Research report with a computer-assisted proof, 11 December 2026.

For a convex body K in three dimensions let m(K) be the least volume of a tetrahedron
containing K. The paper proves

    9/2  <=  sup_K m(K)/vol(K)  <=  25/4 = 6.25 .

The best upper endpoint in the supplied manuscripts is 450/71 = 6.338 (Signed edge
weights); before that 300/47, 162/25, 72/11, 20/3 and 7.63. In terms of r = vol(K)/vol(P)
(P the tetrahedron of facet centroids of a minimum enclosure, m(K)/vol(K) = 27/r) the
new statement is r >= 108/25 = 4.32, against 4.26. The lower endpoint 9/2 is unchanged.

## What is new

* Fractional groupings of the six arc vectors and *tangent-weighted stars*
  (Proposition 3): a family of enclosing tetrahedra that contains the weighted corner of
  the manuscripts as an extreme case.
* Two elementary constraints (H >= S and a column-maximum inequality).
* All inequalities are treated as a linear program in the six support excesses; a dual
  solution is certified on every cell of a subdivision of the 8-dimensional space of
  normalized gap matrices (plus the scale S), instead of one scalar comparison per edge.
* A vertex principle: by concavity a certificate needs to be checked only at the 81
  vertex tuples of a cell and at the ends of the interval of scales.

The construction of the four points, the tree inequality and the mixed-volume bound are
taken from the supplied manuscripts and restated in Section 2.

## Files

| file | content |
|---|---|
| `tetrahedral_tangent_stars.pdf`, `.tex`, `stats.tex` | the paper (stats.tex holds the numbers of Table 1) |
| `tv.cpp` | the verifier used for the reference run |
| `run/` | `drive.sh`, the 64 logs `part_*.out` of the reference run, `top.out` (cells above the cut) |
| `mkstats.py` | aggregates the logs into `stats.tex` and checks that all parts passed |
| `tv_log.cpp` | `tv.cpp` plus optional logging of certificates (no other change) |
| `replay.py` | independent exact (rational) replay of logged certificates |
| `sample/` | 361 logged certificates and the output of the replay |

## Reproducing

    g++ -O2 -ffp-contract=off -o tv tv.cpp
    for p in $(seq 0 63); do ./tv 108 25 64 $p; done     # each must print PASS
    python3 mkstats.py run stats.tex                      # after copying the logs to run/
    python3 replay.py sample/certs*.txt                   # prints PASS

`run/drive.sh` runs the 64 parts on two cores and can be restarted. The reference run took
about two core-hours in total. Leave the environment variables read by `tv.cpp`
(`SW`, `NW`, `NGRP`, `LPSIZE`, `XTRA`, ...) unset; they only change heuristics, never
the checks, but the statistics would differ.

To log certificates yourself:

    g++ -O2 -ffp-contract=off -o tv_log tv_log.cpp
    CERTLOG=certs.txt LOGEVERY=11 ./tv_log 108 25 2000 501

## What is and is not verified

* The geometric reductions (Sections 2-5) are proved in the paper.
* The finite part is the run of `tv.cpp`: every cell is closed either by an exclusion
  test or by a checked dual certificate. All decisions use one-sided bounds: intervals
  with outward rounding, or double evaluation with an explicit forward error bound
  (Section 6.2). It is double precision, **not** exact rational arithmetic.
* `replay.py` recomputes the hypotheses of the vertex principle for a sample of 361
  certificates in exact rational arithmetic, from the logged cell, members and
  multipliers only. This is an independent check of the formulas, not of the coverage.
* There is no second implementation of the traversal (coverage, exclusion tests), and
  certificates outside the sample were not replayed exactly.
* Section 7 (the value 4.374 as the limit of this inequality system, and the matrix
  where it is attained) is numerical evidence only.

## Building the paper

    pdflatex tetrahedral_tangent_stars.tex   # twice
