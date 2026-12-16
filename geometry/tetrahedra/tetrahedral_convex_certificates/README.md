# Enriched Contact Certificates and Asymmetric Tilted Supports for Tetrahedral Enclosures

Research report, 11 December 2026.

## Result

For a three-dimensional convex body `K`, let `m(K)` be the least volume of a tetrahedron containing it, and let `v_* = sup_K m(K)/volume(K)`. This package gives a completed computer-assisted argument for

\[
\boxed{\frac92\le v_*\le
\left(\frac{12150000}{27343}\right)^{1/3}
=7.63091656624587673274\ldots<7.63091657.}
\]

The exact constant remains undetermined. All 125 cases of the new finite contact theorem completed successfully, visiting **19,699,686 nodes with zero unresolved cases**. The analytic certificates, scalar transfer, source and arithmetic audit, and complete execution-record audit also passed. Details and independence limits are in **PROOF_STATUS.md**.

| Supplied report | Final threshold `theta` | Upper endpoint `9 theta^(-1/3)` |
|---|---:|---:|
| Joint tilted-support inequalities | `81791/50000` | `7.638311020399449...` |
| Tilted variance, numbered attachment | `409/250` | `7.638030876468966...` |
| Local product envelopes | `81809/50000` | `7.637750773632377...` |
| Asymmetric tilted contacts | `81859/50000` | `7.636195394593653...` |
| Sharp contact certificates, strongest supplied report | `163723/100000` | `7.636117658894425...` |
| **This paper** | **`82029/50000`** | **`7.630916566245876...`** |

Relative to the strongest of the five supplied reports, the upper endpoint decreases by `0.005201092648548997529...`. With the lower endpoint fixed at `4.5`, the interval width decreases from `3.136117658894425...` to `3.130916566245876...`, approximately **0.1658449463%**. Exact rational cubing proves the strict bracket `7.63091656 < (12150000/27343)^(1/3) < 7.63091657`; decimal expansions are presentation data.

## What changes in the proof

The strongest new computational ingredient is a complete finite contact theorem at `theta0=41/25=1.64`, stronger than the finite bases supplied with the reports. The primary verifier adds the nonnegative defect weights `24, 32, 40, 48, 64` after its original candidate family. The acceptance inequalities and closed-domain coverage are preserved, and the larger native integer expressions have explicit overflow bounds. Its complete parameter tuple is

```text
41 25 16928 8192 16928
```

Here the retained depth is `D0=16928/8192=529/256`. The new theorem has its own complete execution; it is not obtained by reinterpreting old logs.

For the analytic transfer, the proof combines ideas from all five inputs, using especially the two later reports. The asymmetric-contact report supplies a rational convex dual for the full transformed-product constraint and stronger contact bounds at the greatest original depth. The sharp-support report supplies a centered-variance envelope, affine pair bounds, and a sixteen-vertex amplification. New compatible parameters give two diagonal certificates, two envelope intervals, three affine-pair intervals, and sixteen strictly positive amplification margins. Together they force original total supporting depth greater than `2.06764` in any target counterexample.

The reflected-hull transfer then converts the completed finite theorem into the final threshold `theta=82029/50000=1.64058`. The paper reconstructs the required geometric arguments and distinguishes inherited lemmas, new parameter certificates, and the enriched finite computation.

## Contents

- **tetrahedral_convex_certificates.pdf** and **tetrahedral_convex_certificates.tex**: the paper and its LaTeX source.
- **code/**: exact analytic producers and independent checkers, the primary and selected independent finite verifiers, the full-run driver, and record and arithmetic auditors.
- **verification/**: final parameters and rational certificates, all 125 new primary logs and their manifest, independent review records, source diffs, and the selected independent finite replay.
- **figures/**: included explanatory figures. Figures are not used to accept proof inequalities.
- **inputs/**: byte-preserved copies of all **five** uploaded ZIP archives. **verification/input_manifest.json** maps package names to original upload names and records their sizes and SHA-256 hashes.
- **sources/verify_contacts_inherited.cpp**: the unchanged starting primary verifier, for comparison with the new source.
- **SOURCES.md**, **PROOF_STATUS.md**, and **SHA256SUMS.txt**: attribution, proof scope, and delivered-file identities.

## Fast exact checks

Run from the package root with Python assertions enabled:

```sh
python3 code/check_analytic.py verification/final_parameters.json \
    --output-dir verification/recheck
python3 code/check_diagonals_independent.py \
    verification/final_parameters.json \
    verification/recheck/diagonal_certificate.json \
    --output verification/recheck/diagonal_independent.json
python3 code/sharp_independent.py \
    verification/recheck/sharp_certificate.json \
    --output verification/recheck/sharp_independent.json
python3 code/check_transfer.py verification/final_parameters.json \
    --output verification/recheck/transfer_certificate.json
python3 code/audit_finite_parameters.py 41 25 16928 8192 \
    --source code/verify_contacts.cpp \
    --output verification/recheck/arithmetic_audit.json
python3 code/audit_records.py verification/primary \
    --source code/verify_contacts.cpp \
    --parameters 41 25 16928 8192 16928 \
    --output verification/recheck/record_audit.json
```

Proof decisions in these commands use Python's standard library and exact integers or fractions. The independent diagonal checker solves denominator-cleared tangent equations and compares the complete rational certificates. The independent sharp-envelope checker reconstructs the Bernstein coefficients by rational interpolation, checks the complete interval cover, and reevaluates all sixteen vertices. The execution-record auditor checks the source identity, every log hash, all 125 root ranges, exact headers and caps, return codes, and both tree-accounting identities. Auditing those records does not repeat the finite traversal.

## Repeat the full finite computation

Choose a new or empty output directory:

```sh
python3 code/run_finite.py --workers 7 \
    --output verification/fresh_full_run
python3 code/audit_records.py verification/fresh_full_run \
    --source code/verify_contacts.cpp \
    --parameters 41 25 16928 8192 16928 \
    --output verification/fresh_full_audit.json
```

The driver compiles the primary source with a C++17 compiler supporting signed `__int128_t`. Keep assertions enabled: do not use `-DNDEBUG` or Python's `-O`. Changing the worker count changes elapsed time, not the mathematical domain. Every one of the 125 cases must return successfully; an unresolved cell or exhausted resource limit is a failed proof attempt.

The separate independent finite implementation was freshly run only on case `124`, with the same parameters. Its `79,909`-node result checks a weaker alternative: a corner at least `theta0`, or a positive-defect sum at least `R0-1-D0`. The primary theorem uses the stronger outward thresholds `tau0` and `C0`. This selected replay is not a second complete finite proof. Its exact invocation and scope are in **verification/selected_replay_manifest.json** and **verification/FINITE_ONLY_SCOPE.md**.

## Build the paper

The PDF can be built with Tectonic:

```sh
tectonic -X compile --keep-logs tetrahedral_convex_certificates.tex
```

A standard LaTeX installation can instead use:

```sh
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_convex_certificates.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_convex_certificates.tex
```

Required figure PDFs are included. This is a computer-assisted mathematical proof, not a proof-assistant formalization. The numerical improvement is measured against the five supplied reports; no exhaustive worldwide priority claim or optimality claim is made.
