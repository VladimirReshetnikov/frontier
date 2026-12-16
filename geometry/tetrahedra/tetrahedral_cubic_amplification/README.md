# Cubic Contact Amplification and Sharper Tetrahedral Enclosures

Research paper prepared for Vladimir Reshetnikov, 11 December 2026.

## Result

For a three-dimensional convex body \(K\), let \(m(K)\) be the minimum
volume of an enclosing tetrahedron and let \(v_*=\sup_Km(K)/|K|\).
The paper establishes

\[
\boxed{\frac92\le v_*\le
\left(\frac{2008546875}{4521778}\right)^{1/3}
=7.629994853874368535492671749883\ldots<7.63.}
\]

The strongest supplied report is the newly added
**tetrahedral_depth_profiles(1).zip**, whose endpoint is
\(7.630067850434815548241954240152\ldots\).
The new bound is smaller by
\(0.000072996560447012749282490269\ldots\).
The interval width above \(9/2\) decreases by approximately
\(0.00233210793\%\). This is a strict, modest improvement; the exact
extremal constant remains undetermined by these arguments.

The principal deliverables are **tetrahedral_cubic_amplification.pdf**
and **tetrahedral_cubic_amplification.tex**. The main TeX file contains
the complete manuscript and uses the two supplied vector figures.

## What is new

The analytic argument retains the dependence of actual-contact lower
bounds on total supporting depth, removes unnecessary feasibility
restrictions on comparison weights, keeps the positive logarithmic
derivative in the diagonal dual, and retains the complete quadratic
and cubic deficit terms in each directed-gap row product.

These terms preserve separate affinity, so the same sixteen-vertex
proof applies on each deficit box. A finer partition near the weakest
supporting depths gives 63 closed intervals and improves the authorized
original total depth from \(2.0688\) to \(2.0689\).

The completed finite theorem at
\(\theta_0=41/25,\ D_0=529/256\) is inherited from the newest attachment.
The exact paired-excursion transfer gives

\[
\theta=\frac23+\frac{2.0689}{529/256}
                   \left(\frac{41}{25}-\frac23\right)
=\frac{13565334}{8265625}.
\]

The scalar pair margin is zero at this endpoint. The actual margin
is strict because the analytic theorem forces the original depth to
be strictly greater than \(2.0689\). The other three scalar transfer
margins are strictly positive.

## Verification

All nine steps of the packaged verification replay pass.

| Component | Exact coverage |
|---|---:|
| Closed supporting-depth intervals | 63 |
| Rational diagonal certificates | 126 |
| Amplification vertices | 1,008 |
| Envelope intervals | 127 |
| Pair-product intervals | 249 |
| Recorded Bernstein coefficients | 10,573 |
| Independently reconstructed coefficients | 10,827 |
| Supplied finite root cases | 125 |
| Supplied finite visited nodes | 19,699,686 |
| Supplied finite maximum recursion depth | 35 |
| Unresolved finite cases | 0 |

The independent analytic checker imports no primary verification
modules. It reconstructs the rational geometry, dual multipliers,
polynomials, and all full cubic row products. Degree elevation explains
the larger reconstructed coefficient count; every recorded coefficient
is matched.

The supplied finite source, arithmetic ranges, complete records, source
extension, and provenance inventories are freshly audited. The native
finite traversal itself was not rerun in this work. Its historical
independent case-124 record is included with its narrower scope stated
explicitly. This is computer-assisted mathematics, not a proof-assistant
formalization.

## Main files

| Path | Purpose |
|---|---|
| tetrahedral_cubic_amplification.pdf | Complete paper |
| tetrahedral_cubic_amplification.tex | Main TeX source |
| code/depth_strata_parameters.json | All exact analytic parameters |
| code/verify_depth_strata.py | Primary analytic certificate generator |
| code/verify_strata_independent.py | Independent analytic reconstruction |
| code/verify_transfer.py | Exact scalar transfer and endpoint comparison |
| code/verify_transfer_independent.py | Independent integer-root scalar audit |
| code/audit_supplied_finite.py | Additional source, constants, inventory, and complete-record audit |
| code/audit_finite_source_independent.py | Independent native-arithmetic reconstruction |
| code/verify_all.py | One-command exact replay |
| finite/ | Unchanged supplied finite source, complete records, and provenance |
| verification/analytic/ | All 63 analytic certificate records |
| verification/independent_depth_strata.json | Independent analytic receipt |
| verification/transfer.json | Scalar transfer and exact endpoint enclosure |
| verification/independent_transfer.json | Independent scalar receipt |
| verification/finite_current_audit.json | New complete finite-record audit |
| verification/replay/summary.json | Successful nine-step packaged replay |
| verification/input_manifest.json | Exact names, sizes, and hashes of all four uploaded ZIP files |
| verification/finite_scope.md | Current attachment and historical finite provenance |
| sources/ | [Comparison papers](sources/README.md) on asymmetric contacts, depth caps and sharp supports |
| figures/ | Vector PDF figures and PNG previews |
| PROOF_STATUS.md | Exact dependencies, independence, and trust boundary |
| SOURCES.md | Input provenance and primary published references |
| SHA256SUMS | Final package checksums |

## One-command exact replay

Run from the extracted package directory:

~~~bash
python3 code/verify_all.py
~~~

Python 3 and its standard library suffice. Assertions must remain enabled;
do not use Python's **-O** option. This command regenerates the analytic
records, runs both analytic and scalar implementations, and audits the
complete supplied finite package. It writes to **verification/replay/**.
It does not execute a new native finite search.

## Full native finite reproduction

A C++17 compiler with signed 128-bit integer support, such as GCC, is
required. From the package directory:

~~~bash
python3 finite/code/run_finite.py --workers 8 \
  --output verification/fresh_finite

python3 finite/code/audit_records.py verification/fresh_finite \
  --source finite/code/verify_contacts.cpp \
  --output verification/fresh_finite_audit.json
~~~

The output directory must be fresh and empty. Keep C++ assertions
enabled. The runner fixes the parameter tuple
**41 25 16928 8192 16928**. Worker count affects scheduling only.
A partial run, nonzero exit, unresolved cell, failed assertion, or
resource-limit exit is not a complete finite certificate.

The internal finite README is preserved from the preceding report and
describes the earlier enriched-contact packaging. The current provenance
chain is: newly supplied depth-profiles archive, then its embedded
enriched-contact finite package. No partial working run from this
investigation is used as a premise.

## Rebuild the paper

The vector figure PDFs are already supplied. Either command can build
the main document:

~~~bash
tectonic tetrahedral_cubic_amplification.tex
~~~

~~~bash
latexmk -pdf -interaction=nonstopmode tetrahedral_cubic_amplification.tex
~~~

Optional figure regeneration requires NumPy and Matplotlib:

~~~bash
python3 code/make_figures.py
~~~

Figures and approximate decimals are explanatory. Every proof acceptance
uses fractions or integers on a continuous domain.

## Further results and scope

The paper proves an additional original-position relation
\(b_{ij}+b_{ik}+\alpha_l\ge1\) and states its correct reflected-hull
version. It also gives a concave-quadratic row-envelope extension that
preserves the sixteen-vertex argument. These results are identified as
unused by the present certificate and offer concrete directions for
further improvement.

The improvement is asserted relative to the supplied reports. The
bibliography provides primary mathematical context without an
exhaustive priority claim.
