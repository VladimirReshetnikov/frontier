# Coupled Depth Caps and a Stronger Finite Domain for Tetrahedral Enclosures

Research report prepared for Vladimir Reshetnikov, 11 December 2026.

## Result

For a three-dimensional convex body K, let m(K) be the least volume of a
tetrahedron containing K, and let v_* be the supremum of m(K)/volume(K).
The paper proves the exact computer-assisted bound

```text
9/2 <= v_* <= (7231623046875/16257362402)^(1/3)
             = 7.633585326628922501130048678339...
```

The strongest actual input has upper endpoint

```text
(72900000/163723)^(1/3) = 7.636117658894425730273427643525...
```

The decrease is 0.002532332265503229143378965186..., reducing the previous
interval width above 9/2 by approximately 0.08074736157686 percent.
The lower bound is unchanged. The exact extremal constant is not determined.

## What is new

The largest original supporting depth is split at a = 4619/5000.
When all depths are small, all four tilted diagonals improve. When one
depth is large, its actual contact has both an improved upper coordinate
cap and a positive lower cap. Three rational convex duals turn these
conditions into two boxes of diagonal deficits. The complete row-gap
expansion, including quadratic and cubic terms, reduces amplification
to 16 vertices in each box. The sharp variance envelope from the strongest
input is verified at the new exact constants.

The unchanged integer finite engine is executed at a new threshold and
a new fixed total depth:

```text
theta_0 = 819/500 = 1.638
D_0     = 8465/4096 = 2.066650390625
parameter tuple: 819 500 16930 8192 16930
```

The finite computation covers all 125 root cases. Its complete records,
domain and arithmetic audit, and selected sanitizer check are included.
The final normalized target is

```text
theta = 16257362402/9919921875
      = 2/3 + (theta_0 - 2/3)*(2 + 214/3125)/D_0.
```

## Main files

| Path | Contents |
| --- | --- |
| `tetrahedral_coupled_depths.pdf` | Complete research paper. |
| `tetrahedral_coupled_depths.tex` | Complete LaTeX manuscript. |
| `figures/` | Required vector figures, PNG previews, data, and optional regeneration script. |
| `analytic/` | Portable exact analytic checkers, independent implementations, rational parameters, and full certificates. |
| `finite/verify_contacts.cpp` | Unchanged exact finite engine. |
| `finite/run_finite.py` | Full 125-case execution driver. |
| `finite/audit_new_finite.py` | Exact finite-domain, arithmetic, and full-record audit. |
| `finite/records/` | All 125 new primary logs and original execution manifest. |
| `verification/` | Final audits, selected sanitizer record, build and PDF checks. |
| `sources/` | Copies of the three supplied top-level manuscripts and PDFs, with attachment hashes. |
| `notes/` | Mathematical and implementation review notes. |
| `PROOF_STATUS.md` | Verification boundaries and completed proof components. |
| `SOURCES.md` | Attribution and source mapping. |
| `SHA256SUMS.txt` | Hashes of packaged files except the hash manifest itself. |

## Short exact replay

From the archive root, with ordinary Python 3 and assertions enabled:

```sh
python3 analytic/verify_all.py
python3 analytic/audit_duals_transfer.py
python3 finite/audit_new_finite.py \
  --source finite/verify_contacts.cpp \
  --records finite/records \
  --output verification/replayed_finite_audit.json
```

Only Python's standard library is required. Do not use `python -O`.
The unified analytic command performs primary verification and both
independent audits; the next command also permits the dual audit to be
run separately. All acceptance decisions use integers or fractions.
Floating-point numbers in displays and plots do not establish the proof.

The finite record audit checks the supplied complete execution evidence.
It does not rerun every leaf calculation. The complete proof uses the
geometric acceptance argument, source and arithmetic audit, and successful
full execution together.

## Repeat the complete finite computation

A C++17 compiler with signed `__int128_t` support is required. Assertions
must remain enabled; do not add `-DNDEBUG`. The destination must be new
or empty.

```sh
python3 finite/run_finite.py \
  --source finite/verify_contacts.cpp \
  --output verification/replayed_finite \
  --workers 8 \
  --parameters 819 500 16930 8192 16930

python3 finite/audit_new_finite.py \
  --source finite/verify_contacts.cpp \
  --records verification/replayed_finite \
  --output verification/replayed_finite_audit.json
```

The source has SHA-256

```text
2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b
```

The driver executes each root in a separate process because the engine's
node limit is cumulative within a process. An unresolved cell, resource
limit, failed assertion, nonzero exit code, or missing root is a failure.
Execution time depends on the machine and worker count; the original
timing is preserved in the manifest.

## Compile the paper

The vector figures are already supplied. With a standard LaTeX installation:

```sh
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_coupled_depths.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_coupled_depths.tex
```

The delivered PDF was built with Tectonic:

```sh
tectonic -X compile --keep-logs tetrahedral_coupled_depths.tex
```

Optional figure regeneration uses NumPy and Matplotlib:

```sh
python3 figures/make_figures.py
```

## Scope

This is exact computer-assisted mathematics, with a fresh complete primary
finite traversal and independently reconstructed analytic certificates.
It is not a Lean or Rocq formalization, a second independently implemented
complete finite traversal, or a determination of the optimal enclosure
constant. The numerical improvement is compared with the actual three
attached final bounds; no exhaustive worldwide priority claim is made.

