# Contact Floors and a Sharper Bound for Tetrahedral Enclosures

Research paper prepared for Vladimir Reshetnikov, 11 December 2026.

## Result

For a compact three-dimensional convex body K with nonempty interior, let m(K)
be the minimum volume of a tetrahedron containing it. The completed result is

    9/2 <= sup_K m(K)/volume(K)
        <= (3615384375/8139434)^(1/3)
         = 7.629921860107262296945322636086...

Exact integer cube comparisons prove

    7.629921860107262 < upper endpoint < 7.629921860107263.

The latest attachment, `tetrahedral_cubic_amplification(1).zip`, gives

    (2008546875/4521778)^(1/3) = 7.629994853874368535...

The new endpoint is smaller by 0.0000729937671062385473..., reducing the interval
width above 4.5 by approximately 0.00233207307085%. It also improves the preceding
depth-profile report's 7.630067850434815548... by 0.0001459903275532512966....
The lower endpoint is unchanged and the exact extremal constant remains undetermined.

## What changes mathematically

The new proof retains the two largest original supporting depths. Twenty-nine
closed intervals for the largest depth produce seven unsplit cases and twenty-two
pairs of low and high second-depth cases. A small second depth improves a common
contact floor and the deepest contact cap. A large second depth constrains a
second distinct contact row.

The floors retain the actual total sum L. They are nondecreasing and 1-Lipschitz,
so their endpoint values give fixed rational weights with the same tangent
correction as the earlier dual. The convex dual also keeps the positive
logarithmic derivative term. The final amplification retains every quadratic
and cubic term in the row expansion while preserving separate affinity.
These moving-floor, dual, and full-row refinements are also present in the
late cubic-amplification input. The further gain here comes from the second-depth
split, branch-specific shifts, and two forced deficits in its high cases.

The resulting strict depth authorization is

    Gamma = 2069/1000 = 2.069,

compared with 2.0689 in the latest cubic input and 2.0688 in the preceding
depth-profile input. The finite theorem stays at

    theta0 = 41/25, D0 = 529/256.

The exact paired-transfer endpoint is

    theta = 2/3 + (Gamma/D0)*(theta0-2/3) = 8139434/4959375.

The zero scalar pair margin is valid because actual original depth is strictly
greater than Gamma. Every other scalar transfer margin is positive.

## Verification totals

| Component | Count |
| --- | ---: |
| Closed largest-depth bands | 29 |
| Base / low / high cases | 7 / 22 / 22 |
| Total deficit boxes | 51 |
| Distinct active rational convex duals | 94 |
| Distinct envelope/pair parameter sets | 32 |
| Distinct triple-product interval cells | 204 |
| Distinct pair-product interval cells | 223 |
| Distinct nonnegative Bernstein coefficients | 13,621 |
| Complete box vertices | 816 |
| Supplied finite root cases | 125 |
| Supplied finite visited nodes | 19,699,686 |

All vertex margins exceed 1/600. The smallest is approximately
0.0016997728043069227, in the low case for the band [29/40,3/4].
The branch records repeat shared polynomial certificates for convenient
inspection; their repeated cell totals are 318 and 373.

## Files

- `tetrahedral_contact_floors.tex` and `tetrahedral_contact_floors.pdf`: full paper.
- `figures/`: vector figure and PNG preview.
- `code/`: standard-library exact verification, independent reconstruction,
  interface audit, integrated replay, and optional figure generator.
- `verification/`: frozen rational certificates, final receipts, and reviews.
- `finite/`: byte-preserved supplied finite dependency, including source,
  all 125 successful logs, manifests, and inherited auditors.
- [Earlier sources](sources/README.md) include four comparison papers in TeX and PDF.
  The manuscript describes the original six-paper source inventory. The [reference map](../../../source-manifests/tetrahedra-references.tsv)
  locates the depth-profile and enriched-contact papers.
- `PROOF_STATUS.md`: completed proof and verification boundary.
- `SOURCES.md`: provenance and bibliography.
- `SHA256SUMS.txt`: hashes of delivered files, excluding the manifest itself.

The latest cubic report's finite dependency contains the same 146 byte-identical
files, including all 125 primary logs. Exact comparison intervals and this
inventory check are in `verification/latest_cubic_comparison.json`.

Historical notes inside `finite/` belong to the supplied source report. The
top-level proof-status document describes this investigation.

## One-command exact replay

Use Python 3 with assertions enabled; only its standard library is required:

```sh
python3 code/check_all.py --output verification/replay.json
```

This verifies both analytic layers and their independent reconstructions,
all interfaces, both scalar implementations, the exact comparison with the
late cubic report, and the full supplied finite records and native arithmetic.
It does not repeat the full C++ traversal.
Do not use Python's `-O` option.

## Repeat the complete finite traversal

Use a C++17 compiler supporting signed `__int128`, keep assertions enabled,
and choose a new or empty output directory:

```sh
python3 finite/code/run_finite.py \
  --workers 8 --output verification/fresh_finite
python3 finite/code/audit_records.py verification/fresh_finite \
  --source finite/code/verify_contacts.cpp \
  --output verification/fresh_finite_audit.json
```

The driver fixes the tuple `41 25 16928 8192 16928`. Every one of the 125 roots
must succeed. An unresolved cell, node cap, assertion failure, nonzero return
code, or incomplete root coverage is a failed proof attempt.

## Build the paper

The required figure PDF is supplied:

```sh
tectonic -X compile --keep-logs tetrahedral_contact_floors.tex
```

Alternatively, run `pdflatex -interaction=nonstopmode -halt-on-error` on the TEX
source twice. The optional command `python3 code/make_figure.py` uses NumPy and
Matplotlib. Plots and decimal calculations do not determine proof acceptance.

## Scope

This is a computer-assisted mathematical proof with exact new analytic
certificates and independent checks. The finite computation is supplied and
freshly audited; its complete native traversal was not rerun for this result.
It is not a proof-assistant formalization or a second independent full finite
proof. No optimality or exhaustive worldwide priority claim is made.
