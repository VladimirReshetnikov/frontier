# Profiles at the facet centroids: an exact area identity, twisted tests, and the limit of the star tests

Notes on upper bounds for m(K)/|K| (m(K) = least volume of a tetrahedron containing the convex body K in R^3),
written in response to the reports `tetrahedral_areas`, `tetrahedral_tilted_reflections`, `tetrahedral_endpoints`
and `tetrahedral_signed_projections`.

## How this result fits the series

The table below records the comparisons available to this paper. For the original verification argument used in the general rerun, see [Signed projections, Sections 9–10](https://github.com/VladimirReshetnikov/frontier/blob/52abba4f09ce5d65c742d4edf53593bc417a475b/geometry/tetrahedra/tetrahedral_signed_projections/tetrahedral_signed_projections.tex#L609-L808). The [general verifier](verification/general/README.md) is included here. [Adaptive tilts](../tetrahedral_adaptive_tilts/README.md) strengthens both bounds. The profile identity and twisted tests provide a separate reason to read this paper.

## Status at the time of the comparison

| Class | Best bound in the supplied reports | This package |
| --- | ---: | ---: |
| Centrally symmetric | 243/49 = 4.95918 (signed projections) | **no improvement** |
| General | 45/8 = 5.625 (signed projections) | 5400/961 = 5.61914, by re-running the verifier of that report with target 961/200 instead of 24/5 |

* The general bound contains no new mathematics. It is the verifier of the signed-projections report with one
  constant changed (`verification/general/PATCH.txt`). Targets 4.81, 4.82, 4.85, 4.90 fail. Sections 9-10 of that
  report were not re-derived here.
* New and proved by hand: an exact formula for V(K,K,P) of a centrally symmetric body in terms of twelve one-variable
  convex "profiles" (Theorem 3), a sharp bound for the loss of one profile (Lemma 5), and the "twisted tests"
  (Theorem 7 and its corollaries), a family of necessary conditions for minimality valid for every convex body.
* Computer-assisted and self-contained, but weaker than the reports: m(K)/|K| <= 5.3625 and <= 5.1923 for
  centrally symmetric K (`symverify.cpp`, `symverify2.cpp`).
* Numerical only: the star tests used in the endpoint and signed-projection reports cannot give more than
  |K|/|P| >= 5.4649 (m/|K| <= 4.9406) for symmetric bodies; the twisted tests exclude the limiting configuration.
  The twisted tests have not been turned into a bound.

## Contents

* `tetrahedral_profiles.tex`, `tetrahedral_profiles.pdf` - the paper (8 pages).
* `verification/checks.py`, `checks.txt` - floating-point sanity checks of the identities and tests.
* `verification/limits.py`, `limits.txt` - the limit of the star tests on uniform spiky data.
* `verification/symverify.cpp`, `run_symverify.txt` - certificate for |K|/|P| >= 5.035 (symmetric K; single tilts).
* `verification/symverify2.cpp`, `run_symverify2.txt` - certificate for |K|/|P| >= 5.2 (symmetric K; double tilts).
* `verification/explore_combined.cpp`, `explore.txt` - exploration tool only; no statement depends on it.
* `verification/general/` - `verify.cpp` (signed-projections verifier with the patch), `direct.hpp` (unchanged),
  `PATCH.txt`, `run.sh`, and the logs `run.txt` (see the note at its top for the compiler flags used).

## Reproduce

    cd verification
    python3 checks.py ; python3 limits.py
    g++ -O2 -fopenmp -o symverify  symverify.cpp  && ./symverify  5035 1000 2     # about 30 s on 2 cores
    g++ -O2 -fopenmp -o symverify2 symverify2.cpp && ./symverify2 52 10 2         # about 10 min on 2 cores
    cd general && sh run.sh 2

Python needs numpy and scipy for the two scripts. Nothing has been formalized in a proof assistant.
