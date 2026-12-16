# Weighted Tangents and Shifted Contacts for a Sharper Tetrahedral Enclosure Bound

Research report prepared for Vladimir Reshetnikov, 10 December 2026.

## Result

For every convex body K in three dimensions, there is a containing tetrahedron T with

    volume(T) / volume(K) <= (45562500 / 102191)^(1/3)
                           = 7.639500533363332423620239804762...

Together with the parallelepiped example, the universal constant satisfies

    9/2 <= v_* <= (45562500 / 102191)^(1/3).

The strongest of the three supplied reports gives the upper endpoint
7.647383398388997269723565619906... . The improvement is about 0.00788286503;
the width of that supplied interval decreases by about 0.2504577304 percent.
The exact extremal constant is not determined.

This is a computer-assisted proof with exact integer and rational acceptance
tests. It is not a proof-assistant formalization. The numerical comparison is
with the three supplied reports; no exhaustive bibliographic priority claim
is made.

## Read the paper

- `tetrahedral_shifted_contacts.pdf`: the complete paper.
- `tetrahedral_shifted_contacts.tex`: complete, assembled LaTeX source.
- `figures/depth_transfer_and_bounds.pdf`: the figure required to compile the source.
- `figures/depth_transfer_and_bounds.png`: a convenient raster preview.
- `SOURCES.md`: source descriptions and primary literature links.

The paper proves the geometric reduction, the new analytic inequalities, the
finite-domain alternative, the transfer to the final constant, and the 9/2
lower bound. The weaker supplied reports contribute supporting-contact
compatibility and a sharp reflected mixed-volume budget. The strongest
report supplies the finite-certificate framework.

## Proof dependencies

1. A weighted product-support tangent and weighted Cauchy inequality give the
   contact diagonal bound d <= e - e^2/5 on the specified parameter interval.
2. A stronger shifted-product estimate gives

       Psi(e) = 2 - 6e + (36/5)e^2 - (608/125)e^3
                + (1208/625)e^4 - (2/5)e^5 + (4/125)e^6.

   If Psi(e) >= theta in the proved range, a counterexample must have total
   opposite depth greater than 3+e.
3. The complete primary finite run establishes theta0=327/200 at retained
   depth D=16922/8192 and rational volume ceiling R0=35343/10000. All 125
   excursion-cover roots are required.
4. Retaining the centroid offset in interpolated contacts, and clipping the
   effective excursions at zero, transfers this completed certificate to
   theta=102191/62500. All final scalar comparisons are checked as exact
   rational inequalities.

The numerical experiments mentioned in the discussion at theta=41/25 are
not proof premises. No complete 125-case certificate at that higher threshold
is asserted or included as a proved result.

## Quick checks

Use ordinary Python 3 without `-O`, because the scripts deliberately use
assertions for exact checks. From this directory:

    python3 code/check_weighted_tangent.py
    python3 code/check_transfer.py
    python3 code/check_constants.py
    python3 code/check_records.py
    python3 code/audit_arithmetic.py
    python3 code/check_independent.py

These require only Python's standard library. The exact values, source
hashes, coverage accounting and arithmetic bounds are checked. These short
commands do not replace a fresh execution of the full finite traversal.
The decimal approximations and plotted curves are displays, never proof
acceptance criteria.

`verification/primary/summary.json` records the complete primary case
accounting and aggregate counters. `verification/independent/` contains a
selected-case check by a different implementation, including a GMP build.
Its scope is case 124 only, not a second full 125-case run.

## Fresh full primary replay

Requirements: a C++17 compiler supporting signed `__int128_t` (the recorded
run used g++ 14.2.0), and Python 3. Assertions must remain enabled; do not add
`-DNDEBUG`.

    python3 code/run_verification.py --workers 6

This compiles the frozen primary source and runs all ranges [0,5), [5,10),
..., [120,125). It creates `build/` and `verification/replayed/`, records
compiler information, command arguments, exit codes and hashes, and audits
the complete forest when every process finishes. Fewer workers are valid.
The driver refuses a nonempty output directory to preserve previous records.
For another replay, choose a new directory:

    python3 code/run_verification.py --workers 2 --output verification/replayed_again

The individual command form is

    build/verify_contacts FIRST END 327 200 16922 8192 16922

with the half-open root range [FIRST,END). Passing a selected range is only
a partial check. Every root from 0 through 124 must be covered for the
universal finite premise.

The primary source is unchanged from the supplied support-coupling report:

    SHA-256: 2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b

The delivered logs were generated anew at the new parameters. Original
absolute workspace paths in the run manifest are provenance, not required
replay paths; the portable driver resolves its own directory.

## Independent selected-case replay

See `verification/independent/README.md` for native and GMP build commands,
the exact source change, its arithmetic audit, the selected case, and the
comparison of all integer counters. The independent source uses a different
row-vertex construction and affine-depth minimization implementation, and a
different endpoint scale. Only its analytic depth-authorization gate was
updated to the new theorem.

## Rebuild the PDF

The delivered PDF was built with Tectonic:

    tectonic -X compile tetrahedral_shifted_contacts.tex

A normal LaTeX installation can also use:

    pdflatex tetrahedral_shifted_contacts.tex
    pdflatex tetrahedral_shifted_contacts.tex

The figure is included. Optional figure regeneration uses Python and
Matplotlib:

    python3 code/make_figure.py

The assembled TeX file embeds the parameter and execution tables. The small
TeX tables in `verification/` are also supplied for audit convenience; they
are not additional build dependencies.

## Audit material

- `verification/GEOMETRY_AND_DOMAIN_AUDIT.md`: geometric reductions, outward
  row domains, candidate quantifiers and direct-defect scope.
- `verification/DEPTH_AUDIT.md`: weighted tangent and shifted-product checks.
- `verification/TRANSFER_AUDIT.md`: clipped-excursion transfer and constants.
- `verification/ARITHMETIC_AUDIT.md`: all relevant native integer ranges for
  the frozen primary parameters, including intermediate sums.
- `verification/independent/INDEPENDENT_AUDIT.md`: adapted independent gate
  and remaining arithmetic scope.
- `verification/input_sources.json`: the three input archive identities.
- `SHA256SUMS`: hashes of the delivered files, excluding itself.

The main theorem requires the mathematical arguments, the complete primary
finite traversal, and the exact transfer inequalities together. A successful
hash or scalar check alone does not establish the geometric result.
