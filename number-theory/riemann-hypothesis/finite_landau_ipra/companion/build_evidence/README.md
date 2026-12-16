# Verification record

Three companion modules were compiled successfully against the PRA source at
`161683ec208cf08df64e35d3e159e0d74dd7407f`, with Lean **4.32.0**
(compiler commit `8c9756b28d64dab099da31a4c09229a9e6a2ef35`) and
Mathlib revision `81a5d257c8e410db227a6665ed08f64fea08e997`.
The checked repository's tracked worktree remained clean. The ordinary
Lean 4.35 GRH blueprint was not built or imported.

The combined import closure has **371 repository modules plus three companion
modules**. `build_report.json` records their source SHA256 hashes, compiler
version, cached/fresh status, and the final successful result. All 374 local
compilation logs are in `logs/`; the three target logs contain the printed
axiom dependencies. Those dependencies are only `propext`, `Classical.choice`,
and `Quot.sound`. There is no `sorryAx` and no newly declared axiom.

`verification_manifest.json` records the exact final companion source hashes
and distinguishes checked sources from the uncompiled adapter.

## Checked results

| Module | Main object-level results |
|---|---|
| `LowerBoundSchedule` | Finite geometric sum by quantifier-free PRA induction; a dyadic tail bound with no factor for the number of terms; a backward schedule paying a 512-fold stage demand; the geometric gap payment with denominator 64; upward-closed real-precision and final-length choices. |
| `NormalizedRootBound` | Real normalized-transform cap `Cr+Bm+Er`; germ cap `Bv+Bm+Eoff`; untwisted root-sum cap `Bt+(E2+Bv+Bm+Eoff+Bc)*kv/kl`, under all explicitly listed proof-object hypotheses. |
| `PositiveWindowCap` | Convert a one-sided scalar upper bound on a nonnegative comparator into a modulus bound for the Gaussian rational it dominates. Both `rationalLE` and the existing `RationalValueBounds.upper` formats are accepted. |

All theorem conclusions are the actual project's judgments
`Γ ⊢[PRAAx] φ`. These files do not substitute evaluation in the standard
natural numbers for an arithmetic derivation.

## Reproduction

Prepare the stated repository revision, the stated Lean executable, and a
Mathlib checkout with its compiled dependencies. Set the paths below to those
locations and to this extracted companion directory; use a fresh output
directory. The builder reads the repository source without modifying it.

```sh
python3 companion/scripts/build_lean.py \
  --repo /path/to/RH \
  --mathlib /path/to/mathlib4 \
  --lean /path/to/lean-4.32.0-linux/bin/lean \
  --companion /path/to/companion/lean \
  --output /path/to/fresh-output \
  LowerBoundSchedule NormalizedRootBound PositiveWindowCap
```

The script compiles only the selected local import closure and records full
logs. It rejects a fresh successful compilation whose printed output reports
`sorryAx`. The final theorem-level `#print axioms` outputs supply the relevant
transitive dependency check for the new results.

## Scope limits

`HorizontalGridAdapter.lean` is **uncompiled** and is not included among the
checked results. Its import closure includes about 3,150 repository modules.
It proposes bounded-quantifier reordering after row margins have already been
derived; it does not derive the analytic row-step hypothesis.

The checked results do not prove phase compatibility, normalized-transform
agreement, finite Cauchy coefficient bounds, a horizontal start at arbitrary
height, or the required row-step schema. They do not close the RH judgment.
The dyadic tail lemma also does not by itself prove that the actual analytic
coefficient tail is bounded termwise by that geometric sequence.
