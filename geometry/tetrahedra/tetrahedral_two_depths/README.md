# Two Largest Supporting Depths and Stronger Tetrahedral Enclosures

Research paper prepared for Vladimir Reshetnikov, 11 December 2026.

## Result

For a three-dimensional convex body K, let m(K) be the least volume of a
tetrahedron containing K, and put v_* = sup_K m(K)/volume(K).

    9/2 <= v_* <= (451923046875/1018547758)^(1/3)
                 = 7.6271279297721990965373429914808959856...

The strongest actual attachment proves

    v_* <= (2008546875/4521778)^(1/3)
           = 7.6299948538743685354926717498830465509...

The decrease is 0.0028669241021694389553287584..., or approximately
0.091595169833% of the previous interval width above 4.5.
The lower endpoint is unchanged.

The main exact parameters are

    analytic depth excess e = 3429/50000
    authorized total Gamma  = 103429/50000 = 2.06858
    second-depth cutoff B    = 4/5
    finite threshold theta0  = 821/500 = 1.642
    retained depth D0        = 529/256
    final target theta       = 1018547758/619921875

The new geometry retains the two largest original supporting depths.
If the second is small, the first contact receives improved upper and
lower caps. If the second is large, a second contact row receives a
separate diagonal certificate. Both branches improve the common
lower contact cap.

There are 86 closed analytic profiles, 197 diagonal duals, 1,376
amplification vertices, 980 polynomial cells, and 31,796 recorded
Bernstein coefficients. An independent implementation reconstructs
the geometry, duals, coefficients, and vertices.

The finite result is a fresh complete run of the inherited enriched
integer engine at the new threshold. It covers all 125 root cases.
The complete records and source/arithmetic audits are included.

## Separate analytic-only improvement

Keeping the supplied finite theorem at theta0=41/25, the new geometry
separately authorizes Gamma=2.069, giving

    theta = 8139434/4959375
    v_* <= (3615384375/8139434)^(1/3)
           = 7.6299218601072622969453226360863701654...

This isolates a strict improvement from the analytic argument.
The main authorization 2.06858 is tested at a different, larger target
theta than the previous 2.0689; those numbers alone are not directly
comparable.

## Contents

| Path | Purpose |
|---|---|
| tetrahedral_two_depths.pdf | Complete paper. |
| tetrahedral_two_depths.tex | Complete TeX manuscript. |
| data/results.tex | Display constants and completed verification counts. |
| data/parameters_main.json | Frozen main analytic certificate inputs. |
| data/parameters_secondary.json | Frozen analytic-only inputs. |
| code/verify_dichotomy.py | Primary exact analytic verifier. |
| code/verify_independent.py | Independent analytic reconstruction. |
| code/certify_sharp_envelope.py | Inherited exact polynomial construction. |
| code/sharp_independent.py | Inherited independent polynomial reconstruction. |
| code/verify_transfer.py | Exact scalar transfers and endpoint comparisons. |
| code/verify_transfer_independent.py | Independent scalar checks. |
| code/verify_all.py | Analytic replay and finite evidence audits. |
| finite/code/ | Unchanged finite engine, full-run driver, and audits. |
| finite/records/ | Fresh complete 1.642 finite records and manifest. |
| finite/inherited_1640/ | Supplied complete 1.64 records. |
| verification/main/ | All main profile certificates. |
| verification/secondary/ | All secondary profile certificates. |
| verification/ | Independent audits, records, review notes, and PDF checks. |
| figures/ | Vector and PNG figure plus data. |
| sources/ | [Coupled-depth and cubic reports](sources/README.md) with the original three-input manifest. |
| SOURCES.md | Attribution and input provenance. |
| PROOF_STATUS.md | Completed proof components and verification limits. |
| SHA256SUMS.txt | Hashes of packaged files except the hash manifest. |

The parameter files retain numerical discovery annotations, which the
verifiers ignore. Every acceptance test uses exact integers or fractions
and reconstructs all geometric weights.

## Replay

Run from this archive's root using ordinary Python 3:

    python3 code/verify_all.py

No third-party Python package is required for proof verification.
Assertions must remain enabled. Do not use python -O.

This command reruns both exact analytic certificates, their independent
reconstructions, the two scalar transfers, and the finite record and
arithmetic audits. It does not repeat the expensive native finite
traversal. See finite/README.md for that complete rerun.

The analytic certificates cover continuous domains through rational
polynomial inequalities. They are not floating-point samples.
The finite grid defines outward box endpoints; it does not restrict
the real variables to grid points.

## Compile

The vector figure and numerical macro file are supplied.

    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_two_depths.tex
    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_two_depths.tex

The delivered PDF was compiled with Tectonic:

    tectonic -X compile --keep-logs tetrahedral_two_depths.tex

Optional figure regeneration requires Matplotlib:

    python3 code/make_figures.py

## Scope

This is exact computer-assisted mathematics, with a new analytic
certificate and a fresh complete finite traversal. It is not a Lean
or Rocq formalization, a second independently implemented full finite
traversal, or a determination of the optimal enclosure constant.
The comparison is with the three supplied final theorems.

