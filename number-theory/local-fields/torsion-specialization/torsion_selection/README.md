# Sharp polynomial bounds for simultaneous torsion specialization

Prepared for Vladimir Reshetnikov, 29 November 2026.

## Main result

For fixed n, positive tolerance delta, prime p, and initial order exponent
h0, the least universally sufficient exponent H for simultaneous
specialization of n integral polynomials at p-power roots of unity satisfies

    H = Theta(B^n),

where B is their total reference valuation. The result controls the sum of
positive valuation losses. It is uniform in polynomial degree, coefficient
ramification, and the permitted comparison radius.

This resolves the order-of-growth part of the pinned repository's question
cost:q:cardinality(b). The previous upper bound included
(log B)^2 log log B. The new proof uses weighted least-occupied paths and
a convex potential whose logarithm is concave.

The manuscript also proves:

- an explicit endpoint, with constants and integer rounding;
- the uniform law H comparable to B (1+B/delta)^(n-1) for B >= 64n and
  delta >= 1, uniformly in p;
- an exact endpoint at sufficiently large tolerance;
- product bounds for unequal member budgets and tolerances;
- extensions to integral power series, fixed multivariable dimension, and
  Lubin–Tate torsion.

The actual torsion order is p^H; the result is polynomial in the *exponent*.

## Contents

- sharp_torsion_selection.pdf: complete mathematical manuscript.
- sharp_torsion_selection.tex: standalone editable LaTeX source.
- verification/check_weighted_greedy.py: independent exact finite tests
  of the weighted residue-tree lemma and integer capacities.
- verification/check_bounds.py: exact checks of potential increments,
  all two-member subset-root packets on the first three binary shells,
  the lower construction, and endpoint algebra.
- verification/*_results.json: recorded deterministic outputs.
- reviews/: independent analysis passes from this research session.
- formalization/PLAN.md: precise Lean formalization blueprint.
- provenance.json: source pin, paths, hashes, and source-label map.
- SHA256SUMS: checksums for the package files.

## Reproduce the checks

Python 3.10 or later; no third-party Python packages are needed:

    python3 verification/check_weighted_greedy.py
    python3 verification/check_bounds.py

Each command asserts every tested condition and rewrites its adjacent result
JSON. A failed assertion exits unsuccessfully. Run without the Python -O
optimization flag, which disables assertions.

## Rebuild the PDF

The source uses standard LaTeX packages:

    pdflatex -interaction=nonstopmode -halt-on-error sharp_torsion_selection.tex
    pdflatex -interaction=nonstopmode -halt-on-error sharp_torsion_selection.tex

Alternatively:

    tectonic sharp_torsion_selection.tex

The delivered PDF was compiled with pdfTeX 1.40.26 (TeX Live 2025/dev/Debian).
All 13 pages were rendered and visually inspected. The final build has no
unresolved references or citations and no overfull boxes.

## Proof and novelty status

The complete proof is in the manuscript. The local theorem is unconditional
and does not assume RH or GRH. It develops a torsion-selection mechanism
inside the supplied GRH project.

The comparison is to ProveIt commit
ef7dd0cf7be1ded73d26ec52e8b00e030a50c792. The consolidated article and text
artifacts from all 87 incoming ZIPs at that snapshot were searched for
overlapping results. Related primary literature was consulted.
This supports a specific new improvement over the inspected repository;
publication priority over all literature is not certified.

The new result has not been formalized in Lean or kernel-checked here.
The review notes are independently tasked model analysis passes within this
session, not external peer reviews. Exact finite checks supplement the proof and
do not establish its universal quantifiers.

The leading asymptotic constant, the full transition as tolerance tends
to zero, and sharp bounds over prescribed coefficient fields remain open.
