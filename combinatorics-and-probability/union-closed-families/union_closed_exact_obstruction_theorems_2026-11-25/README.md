# Exact linear obstruction bounds for robust abundance

[Union-closed families](../README.md) · [Paper](paper.pdf) · [TeX](paper.tex) · [Review](../../REVIEW.md)

Call a fixed pair of points with missing-generator types T and S robust if its mean frequency is at least one half in every translate. Theorem 3.2 gives an exact obstruction test for this property. At overlap t ≥ 2, some failing pairs require all t auxiliary types in the shortest witness. This resolves the question left by the [five-type study](../union_closed_five_type_obstructions_2026-11-25/README.md).

- **Sections 3–4** classify minimal obstructions. They give additive and trace-weighted deficits, a sharp mean-frequency bound after tests through order t−1 and an even-cardinality half-frequency criterion.
- **Sections 5–7** give Helly tests, a higher-order equivalence, two large-overlap constructions and a transfer theorem across distinguishable translates.
- **Section 8** proves coNP-completeness on antichains with at most two types per co-singleton trace. For small overlap and few essential exterior constraints, Theorem 8.2 gives a bit-mask algorithm. The last proposition relates the dependence on the overlap to choosing a bounded number of sets in Set Cover.

## Evidence

[Inputs for the counting argument](provenance.md) and [inputs for the recognition problem](recognition_sources.md) describe the antecedents. The following finite checks supplement the proofs.

- [Distinct-union and deficit checks](verify.py) · [recorded results](verification.json) · [sample input](example_overlap4.json) · [sample result](example_overlap4_result.json).
- [Trace lifting, incidence and SAT reduction checks](verify_recognition.py) · [recorded results](verification.txt).
- [Independent exterior-mask comparison](../../review_checks.py) against direct enumeration of distinct unions in every translate on small systems.

Build twice with pdfLaTeX or use the [Makefile](Makefile). A [SHA-256 list](SHA256SUMS) covers this directory. Recognition concerns a specified pair and gives no general existence theorem for Frankl’s conjecture.
