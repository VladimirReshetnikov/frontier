# Sharper Contact Certificates for Tetrahedral Enclosures

Research report prepared for Vladimir Reshetnikov, 11 December 2026.

## Main result

For a three-dimensional convex body K, let m(K) be the minimum volume of a tetrahedron containing K, and let v_* be the supremum of m(K)/volume(K). This paper proves the computer-assisted bound

```text
9/2 <= v_* <= (72900000/163723)^(1/3)
             = 7.6361176588944257302734276435...
```

The normalized target is theta=163723/100000.

The strongest of the three supplied reports gives

```text
v_* <= (36450000/81809)^(1/3)
     = 7.6377507736323777229326113296...
```

The exact decrease of the upper endpoint is

```text
(36450000/81809)^(1/3) - (72900000/163723)^(1/3)
= 0.0016331147379519926591836861...
```

This removes approximately 0.0520473057222% of the previous interval width above 4.5. The lower endpoint remains 9/2. The exact extremal constant and the identity of extremizing bodies are not determined.

The paper also separates out an analytic improvement using the inherited finite theorem alone:

```text
v_* <= (1518750/3409)^(1/3)
     = 7.6375329442744284854914987765...
```

That subsidiary result decreases the strongest attachment's endpoint by 0.0002178293579492374411125531.... The stronger main result combines the new analysis with a freshly completed finite theorem at theta_0=409/250.

## What is new

The proof retains the full tilted product constraint when bounding support-point diagonals, strengthens one diagonal by using the row of largest original supporting depth, and uses the sharp relation between centered variance and the third centered product. A local coordinate barrier then gives an affine lower bound for every two-factor shifted product. Separate concavity reduces the final four-row amplification to sixteen exact vertex inequalities.

The finite verification engine is the unchanged source supplied with the earlier reflected-contact-hulls report. This work executes it over the entire new domain at

```text
theta_0 = 409/250,  D_0 = 8461/4096,
parameter tuple: 409 250 16922 8192 16922.
```

All 125 root cases passed, covering 20,431,471 visited nodes with no unresolved cases. This is a fresh full execution at stronger finite parameters, followed by a separate complete-record and arithmetic audit. It is not merely an audit of the inherited execution logs.

## Package guide

| Item | Contents |
|---|---|
| `tetrahedral_sharp_supports.pdf` | Complete paper. |
| `tetrahedral_sharp_supports.tex` | Complete LaTeX manuscript. |
| `figures/` | Included vector figures, PNG previews, plotted data, and optional regeneration script. |
| `code/verify_analytic.py` | Integrated exact diagonal, envelope, aggregation, independent reconstruction, and final transfer checks. |
| `code/parameters.json` | Main theorem's rational parameters. |
| `code/parameters_old_base.json` | Subsidiary analytic theorem using the inherited finite base. |
| `code/verify_contacts.cpp` | Unchanged exact finite verification engine. |
| `code/run_finite.py` | Driver for a complete 125-case execution in a fresh output directory. |
| `code/audit_finite.py` | New finite parameter, arithmetic-range, cover, and optional complete-record audit. |
| `verification/analytic/` | Completed main analytic certificates and independent checks. |
| `verification/analytic_inherited_base/` | Completed subsidiary analytic certificates and independent checks. |
| `verification/finite/` | All 125 newly executed finite cases and their run manifest. |
| `verification/finite_audit.json` | Completed audit of the new finite theorem and its full execution records. |
| `verification/exploratory_1638/` | Failed higher-threshold exploratory records; these supply no proof premise. |
| `inherited/reflected_contact_hulls/` | Earlier geometric development, source, audits, and complete inherited finite records. |
| [Inputs](inputs/README.md) | Two tilted-variance ZIPs and the archive reference for the local-envelope paper. |
| `PROOF_STATUS.md` | Precise separation of proofs, fresh executions, audits, and limitations. |
| `SOURCES.md` | Input provenance, attribution, and literature references. |
| `SHA256SUMS.txt` | Manifest of delivered file hashes, excluding itself. |

## Reproduce the short exact analytic checks

Run commands from the package root with Python 3 and its standard library. Keep assertions enabled; do not use Python's `-O` option.

```sh
python3 code/verify_analytic.py --output verification/analytic_replay
```

This regenerates the main diagonal, sharp-product, affine-pair, sixteen-vertex, and scalar-transfer certificates. It also independently reconstructs the polynomial certificates by exact rational interpolation. The main certificate contains two eight-interval diagonal proofs, a two-interval sharp-product proof, a four-interval affine-pair proof, and sixteen vertex tests.

To reproduce the subsidiary theorem using the inherited finite base:

```sh
python3 code/verify_analytic.py \
  --params code/parameters_old_base.json \
  --output verification/analytic_inherited_base_replay
```

Both commands check exact rational inequalities. Decimal values are explanatory outputs after acceptance. Neither command repeats the finite contact traversal or establishes its geometric interpretation by itself.

## Audit the delivered complete finite records

```sh
python3 code/audit_finite.py \
  --source code/verify_contacts.cpp \
  --records verification/finite \
  --output verification/finite_records_replay_audit.json
```

This checks the new constants, outward cap cover, exact row-vertex arithmetic, native integer bounds, source identity, all root indices, parameter headers, successful return codes, log hashes, and tree-accounting identities. A record audit checks the delivered execution evidence; it does not rerun the leaf computations.

The unchanged finite engine has SHA-256

```text
2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b
```

## Repeat the full finite execution

A full replay requires a C++17 compiler supporting signed `__int128_t`. Keep C++ assertions enabled; do not compile with `-DNDEBUG`. Use a new or empty output directory and explicitly pass the main theorem's five parameters:

```sh
python3 code/run_finite.py \
  --source code/verify_contacts.cpp \
  --output verification/finite_replay \
  --workers 8 \
  --parameters 409 250 16922 8192 16922

python3 code/audit_finite.py \
  --source code/verify_contacts.cpp \
  --records verification/finite_replay \
  --output verification/finite_replay_audit.json
```

All 125 cases must succeed. An unresolved branch, failed assertion, resource limit, nonzero return code, or incomplete case coverage is not a proof. The recorded execution took approximately 848.45 seconds with eight workers in this environment; another machine or worker count can give a different running time.

For a single-case implementation check, compile and run the half-open case range `[50,51)`:

```sh
g++ -O3 -std=c++17 code/verify_contacts.cpp -o /tmp/tetrahedral_verify_contacts
/tmp/tetrahedral_verify_contacts 50 51 409 250 16922 8192 16922
```

A selected case does not replace the complete traversal.

## Build the PDF

The figure PDFs are included. With Tectonic:

```sh
tectonic -X compile --keep-logs tetrahedral_sharp_supports.tex
```

With an installed standard LaTeX distribution:

```sh
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_sharp_supports.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_sharp_supports.tex
```

Regenerating the illustrative figures is optional and requires NumPy, SciPy, and Matplotlib:

```sh
python3 figures/make_figures.py
```

## Scope

This is a computer-assisted mathematical proof, with reconstructed geometric arguments, a freshly completed exact finite traversal, and new rational polynomial certificates. It is not a proof-assistant formalization, an independent second complete implementation of the new finite traversal, or a determination of the optimal enclosure constant. The explicit numerical comparison is with the three supplied reports; no exhaustive worldwide bibliographic priority claim is made.
