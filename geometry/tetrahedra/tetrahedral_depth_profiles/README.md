# Supporting-Depth Profiles and Sharper Tetrahedral Enclosures

Research paper prepared for Vladimir Reshetnikov, 11 December 2026.

## Result

For a three-dimensional convex body `K`, write `m(K)` for the minimum volume of any tetrahedron containing it, and let `v_* = sup_K m(K)/volume(K)`. The completed computer-assisted argument gives

\[
\boxed{\frac92\le v_*\le
\left(\frac{18076921875}{40694834}\right)^{1/3}
=7.6300678504348155482419542401\ldots.}
\]

Exact integer cube comparisons certify

```text
7.630067850434815 < upper endpoint < 7.630067850434816.
```

The strongest supplied report, `tetrahedral_convex_certificates.zip`, gives `7.630916566245876732...`. The present improvement is `0.0008487158110611845024...`, reducing the interval width above `4.5` by approximately `0.0271075831343%`. The exact extremal constant remains undetermined.

| Supplied report | Final threshold theta | Upper endpoint |
|---|---:|---:|
| Supporting depths and tilted products | `216324158/132203125` | `7.637561889170921...` |
| Asymmetric tilted contacts | `81859/50000` | `7.636195394593653...` |
| Sharper contact certificates | `163723/100000` | `7.636117658894425...` |
| Enriched contact certificates, added during the investigation | `82029/50000` | `7.630916566245876...` |
| **This paper** | **`40694834/24796875`** | **`7.630067850434815...`** |

## Main files

- `tetrahedral_depth_profiles.pdf`: the complete paper.
- `tetrahedral_depth_profiles.tex`: single-file LaTeX source.
- `PROOF_STATUS.md`: exact completion status, provenance, and independence limits.
- `SOURCES.md`: supplied reports and primary published references.
- `data/profiles.json`: the complete new rational certificate data.
- `verify_all.py`: one-command analytic, scalar, and finite-record verification.
- `code/`: primary and independent analytic verifiers, independent transfer and source audits, and optional figure generation.
- `finite/`: the complete finite premise from the fourth attachment, including source, all 125 successful root logs, provenance, and fresh audits.
- `verification/`: exact receipts, source review, parameter summary, and integrated replay results.
- `sources/`: byte-preserved top-level TeX and PDF manuscripts from all four inputs.
- `figures/`: publication figures and their PNG previews.
- `SHA256SUMS`: hashes of the delivered files.

The nested historical input archives are not duplicated. The complete finite dependency needed for this result is included separately under `finite/`.

## What is new

The new argument coordinates contact bounds through the largest original supporting depth. Twenty-nine closed depth intervals give distinct common and distinguished tilted-diagonal bounds. Two additional contact lower bounds preserve information that is lost when every row is assigned a separate global worst case. Rational convex duals, sharp product envelopes, affine pair bounds, and sixteen-vertex checks certify the full continuous analytic domain.

The analytic depth authorization increases from `2.06764` in the strongest input to

```text
Gamma = 1293/625 = 2.0688.
```

The supplied completed finite theorem is retained at

```text
theta0 = 41/25 = 1.64,
D0 = 529/256 = 2.06640625.
```

Reflected contact interpolation gives the exact endpoint

```text
theta = 2/3 + (Gamma/D0)*(theta0-2/3)
      = 40694834/24796875.
```

The scalar pair margin is exactly zero at the endpoint. This is valid because a hypothetical counterexample has actual original depth strictly greater than `Gamma`, hence an actual contraction strictly smaller than `D0/Gamma`. The other scalar margins are strictly positive.

## Verification

The new analytic certificate passes both primary and independent exact checks:

| Component | Count |
|---|---:|
| Closed depth profiles | 29 |
| Rational convex duals | 58 |
| Envelope intervals | 58 |
| Pair intervals | 170 |
| Bernstein coefficients | 5,898 |
| Exact box vertices | 464 |

The least corner-product margin is strictly greater than `761/500000 = 0.001522`. It occurs on the profile `[1,41/40]`.

The finite theorem uses the **supplied completed computation**: all 125 roots pass, with 19,699,686 nodes, maximum depth 35, and zero unresolved cases. We freshly audit its source, integer ranges, full record set, and parameter specialization. The full native traversal was not rerun here. The new analytic argument and scalar transfer were verified afresh. This is a computer-assisted mathematical proof, not a proof-assistant formalization or a second independent full finite traversal.

### One-command exact replay

Use Python 3 with assertions enabled; no third-party Python packages are required:

```sh
python3 verify_all.py
```

This replays both analytic checks, both scalar checks, an independent finite source/arithmetic check, the supplied arithmetic audit, the complete-record audit, and an additional parameter-specific record recheck. Its reports are written under `verification/replay/`. It does not traverse the native finite search again.

For a fresh full native finite traversal, follow `finite/README.md`. A C++17 compiler with signed `__int128` support is required. Do not disable assertions or use `-DNDEBUG`.

### Build the paper

The figure PDFs are already included:

```sh
tectonic -X compile tetrahedral_depth_profiles.tex
```

Alternatively, run `pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_depth_profiles.tex` twice, or use `sh build.sh`.

Optional figure regeneration uses NumPy and Matplotlib:

```sh
python3 code/make_figures.py
```

Figures and decimal displays are illustrative; no floating-point computation accepts a mathematical certificate.
