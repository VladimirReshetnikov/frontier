# Finite off-axis Landau continuation in iPRA

Research report prepared for Vladimir Reshetnikov, December 10, 2026.

## Start here

- `finite_landau_ipra.pdf` is the complete report.
- `finite_landau_ipra.tex`, `vertical_design.tex`, `horizontal_design.tex`, and
  `schema_and_status.tex` are its complete LaTeX source.
- `companion/lean/` contains three checked object-language iPRA modules and one
  clearly marked uncompiled interface draft.

**Verdict:** build the shared stage-independent local-cap layer, then the
repaired truncated-vertical construction. Horizontal continuation remains an
attractive larger redesign. Neither candidate has been fully realized for the
actual source programs. No proof of the full grid schemas or RH is claimed.
The horizontal route additionally names the right-strip starting margin and
source corridor needed before its macro row induction.

## Main findings

1. The real positivity theorem bounds the real part of the untwisted root sum
   from above; it does not by itself bound the positive window above.
2. A completed real margin, uniform derivative/split estimates, and the actual
   model dictionary can bound the real model. Grouping the positive window and
   positive head as `W/lambda + Hplus` gives a useful normalized positive pool.
3. Truncated vertical needs a positive degree-tail bound without an upper-degree
   factor, a correctly rescaled node tail, domination on disks, an imaginary
   anchor lower ratio, separate anchor and addition-law radii, and exact
   low-prefix/product identities at the foot.
4. Raw root-count caps introduce another feedback loop through the present
   exponentially expensive far-right source schedules. Uniform local model
   caps and a finite auxiliary-long-polynomial/Cauchy/prefix argument offer a
   concrete repair. The auxiliary degree may depend on source stage, but must
   not enter the continued short-germ degree or clock.
5. The final output contract is exactly the eventual `gridMargin` and
   `gridMarginMirror` families of `StripGridFinal`, with all outer grid and
   margin terms independent of the later principal length.

The report names every remaining supplier contract and separates existing
conditional source facts, new compiled PRA lemmas, finite mathematical proofs,
and unimplemented integration work.

## Revisions and tools

- Repository: <https://github.com/VladimirReshetnikov/RH>
- Repository commit: `161683ec208cf08df64e35d3e159e0d74dd7407f`
- Lean: **4.32.0**, compiler commit
  `8c9756b28d64dab099da31a4c09229a9e6a2ef35`
- Mathlib: `81a5d257c8e410db227a6665ed08f64fea08e997`

The separate ordinary-mathematics Lean 4.35 GRH codebase was consulted only as a
source-level blueprint. It was neither imported nor built with the iPRA code.
The pinned repository's tracked worktree remained clean.

## Checked Lean results

| File | Main results | Status |
|---|---|---|
| `LowerBoundSchedule.lean` | Finite dyadic sum by embedded QF induction; backward-demand majorant; geometric-gap payment with base 64; upward-closed real-precision and length floors | Checked |
| `NormalizedRootBound.lean` | Real normalized-transform cap; off-axis germ cap; untwisted root bound from normalized agreement, twisted cap, regular cap, and a lower factor | Checked |
| `PositiveWindowCap.lean` | Positive scalar ceiling to modulus and domination bound | Checked |
| `HorizontalGridAdapter.lean` | Proposed bounded row/column quantifier reordering after row margins exist | **Uncompiled draft** |

The combined import closure comprises 371 repository modules and three
companions. The theorem-level printed dependencies contain `propext`,
`Classical.choice`, and `Quot.sound`, with no `sorryAx` or newly declared axiom.
All checked conclusions are actual `Gamma |- [PRAAx] phi` judgments.

### Reproduce the targeted Lean build

Prepare the pinned repository, Lean 4.32, and a Mathlib checkout at the pinned
revision with its dependencies built or cached. The original project’s default
full build is not required. From the extracted archive run:

```sh
python3 companion/scripts/build_lean.py \
  --repo /path/to/RH \
  --mathlib /path/to/mathlib4 \
  --lean /path/to/lean-4.32.0-linux/bin/lean \
  --companion companion/lean \
  --output /path/to/fresh-build-output \
  LowerBoundSchedule NormalizedRootBound PositiveWindowCap
```

Use a fresh output directory for a clean reproduction. The script reads the
repository without modifying it. `companion/build_evidence/` includes the
original build manifest, all source hashes, and all local-module logs.
Repository sources and compiled dependency caches are not included in this ZIP.

## Supplementary checks

These checks supplement, and do not replace, the mathematical and Lean proofs.

```sh
python3 scripts/verify_finite_estimates.py
python3 scripts/check_parameter_dag.py
python3 scripts/audit_sources.py --repo /path/to/RH --output verification
```

The first script uses exact rational arithmetic for 4,252 test instances and
counterexamples. The second checks only the explicitly declared conditional
dependency graphs; it also records the two old feedback loops. It does not prove
that the actual Lean suppliers satisfy the new graph. The source audit locates
declarations and computes hashes at the source snapshot.

`verification/artifact_manifest.json` records the files in the finished archive
and their SHA256 digests. The manifest itself is excluded from its own list.

## Rebuild the PDF

With a standard LaTeX installation containing the packages used by the source:

```sh
python3 scripts/build_pdf.py
```

Alternatively, run `pdflatex -no-shell-escape -interaction=nonstopmode
-halt-on-error finite_landau_ipra.tex` twice from the archive root. All report
content is in the four supplied `.tex` files; no external images are needed.

## Scope limits

The positive-polynomial tail, uniform short polar-germ construction, anchor
lower-ratio proof, exact polar-centre simplification, full parameter allocation,
and complete continuation/schema integration are not claimed as newly compiled
PRA derivations. They are proved mathematically or stated as precise remaining
implementation contracts in the report. In particular, stage-uniform local
model caps and fixed-accuracy late-stage source realization remain substantive
open suppliers.

