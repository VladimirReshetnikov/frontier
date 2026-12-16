# Joint Tilted-Support Inequalities for a Sharper Tetrahedral Enclosure Bound

Research report prepared for Vladimir Reshetnikov, 11 December 2026.

## Result

For every three-dimensional convex body K, let m(K) be the minimum
volume of a tetrahedron containing K. The paper proves

    9/2 <= sup_K m(K)/volume(K) <= (36450000/81791)^(1/3)
                               = 7.6383110203994494963...

The strongest supplied report gives 7.6394943036170127264.... The upper
endpoint decreases by 0.0011832832175632301..., reducing the interval
width above 4.5 by approximately 0.03769025%. The exact constant is not
determined.

The new threshold is theta = 81791/50000. The proof combines the supplied
tilted-support construction with the strongest supplied finite contact
theorem, then strengthens the shifted-product estimate by retaining the
product/pair-sum relation, using a local variance bound, and reducing a
four-variable product inequality to five cube-vertex checks by concavity.

## Main files

- `tetrahedral_tilted_variance.pdf`: complete 30-page paper.
- `tetrahedral_tilted_variance.tex`: complete LaTeX manuscript.
- `figures/bound_comparison.pdf`: included publication figure.
- `figures/make_comparison.py`: optional Matplotlib figure generator.
- `code/verify_new_bound.py`: standard-library exact rational checker.
- `code/verify_bernstein_independent.py`: independent symbolic check.
- `verification/new_bound.json`: exact margins and Bernstein coefficients.
- `verification/independent_bernstein.json`: independent identity results.
- `verification/fresh_replays/`: fresh primary and independent finite cases.
- `verification/input_provenance.json`: SHA256 hashes of the three inputs.
- `inherited/reflected_contact_hulls/`: strongest supplied complete proof
  package, with the original finite verifier and all 125 execution records.
- [Earlier sources](sources/README.md) include the shifted-contact TeX and PDF.
- `PROOF_AUDIT.md`: proof dependencies and current verification scope.
- `SHA256SUMS.txt`: hashes of delivered package files, excluding itself.

The bibliography uses the original archive layout. The [reference map](../../../source-manifests/tetrahedra-references.tsv)
locates the earlier tilted-support manuscript and PDF. Sections 8–10
develop that argument with a stronger product estimate.

## Reproduce the new analytic checks

Use Python 3 with assertions enabled:

```sh
python3 code/verify_new_bound.py
```

All proof decisions use integers and `fractions.Fraction`. The script
prints JSON with the selected constants, every positive margin, all
four nontrivial cube-vertex differences, and all 32 exact Bernstein
coefficients. Floating-point and Decimal values are displays only.

The optional independent symbolic reconstruction requires SymPy:

```sh
python3 code/verify_bernstein_independent.py code/verify_new_bound.py
```

It reconstructs the four derivative polynomials directly from their
displayed rational formulas, verifies their Bernstein identities
exactly, and checks additional range conditions. It does not replace
the geometric proof or the inherited finite theorem.

## Audit or replay the inherited finite proof

Quick exact parameter and complete-record audits:

```sh
python3 inherited/reflected_contact_hulls/code/audit_constants.py
python3 inherited/reflected_contact_hulls/code/audit_records.py
python3 inherited/reflected_contact_hulls/code/audit_independent.py
```

To replay the entire 125-case finite traversal, choose a new or empty
output directory:

```sh
python3 inherited/reflected_contact_hulls/code/run_primary.py \
  --workers 4 --output verification/replayed_full
python3 inherited/reflected_contact_hulls/code/audit_records.py \
  verification/replayed_full
```

This requires a C++17 compiler supporting signed `__int128_t`. Keep
assertions enabled. A different worker count changes running time,
not the mathematical domain. All 125 cases must pass; an unresolved
cell or resource limit is a failure.

This paper reuses the supplied complete traversal, comprising
17,679,990 nodes with zero unresolved leaves. Its complete records
were audited. Primary cases 109 and 124, and independent case 124,
were freshly replayed; their counters match the supplied records.
Case 109 also passed with undefined-behavior sanitization enabled.
The full traversal and the GMP execution were not freshly repeated.

## Build the paper

With a standard LaTeX installation and the packages in the preamble:

```sh
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_tilted_variance.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_tilted_variance.tex
```

Tectonic is another option when its bundle is available:

```sh
tectonic -X compile --keep-logs tetrahedral_tilted_variance.tex
```

The figure PDF is already included. Regeneration is optional:

```sh
python3 figures/make_comparison.py
```

## Scope

The result is a computer-assisted mathematical proof. It is not a
proof-assistant formalization. Its explicit numerical improvement
is relative to the strongest of the three supplied reports; no
exhaustive worldwide priority claim is made.
