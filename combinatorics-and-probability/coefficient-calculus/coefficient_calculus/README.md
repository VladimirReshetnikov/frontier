# Sharp Rationality and Exact Certificates in Combinatorial Coefficient Calculus

A research continuation prepared for Vladimir Reshetnikov, December 14, 2026.

## Read the paper

`coefficient_calculus_extensions.pdf` is the complete paper. Its standalone
LaTeX source is `coefficient_calculus_extensions.tex`. No external images,
bibliography database, or additional TeX source files are needed.

The paper develops the following extensions and improvements relative to the
reviewed ProveIt monograph:

1. Exact equality of the solution ideal and the parameter-weighted source
   ideal for coupled formal implicit systems over arbitrary commutative rings.
2. A finite rational solution when the source ideal has power `I^m = 0`, with
   the sharp uniform determinant-denominator exponent `2m - 3`.
3. Optimal refinements using allowed nonlinear degrees and the degree or order
   of an observable; finite source jets and explicit scalar forest profiles.
4. An exact Frobenius formula and sharper denominator exponents for a single
   prime-power nonlinearity in positive characteristic.
5. Integral Good inversion with arbitrary constant terms and zero coordinate
   indices handled by restricting to their active support.
6. Integer lower-set certificates, their exact integral diagonal form, and
   sharp characteristic and prime-power precision thresholds. Bell-weight
   identities need `p(n)` scalar evaluations; near-diagonal partial Bell
   identities need `p(n-k)`.
7. Stronger marked-partition bounds for Stirling numbers and a complete repair
   of the Bell log-concavity argument.

The paper explicitly credits classical inversion, tree enumeration, Newton
interpolation, and log-concavity results. It makes no claim that these underlying
mechanisms are new. Novelty claims are framed as precise extensions or
improvements relative to the reviewed monograph.

## Important scope distinctions

- Denominator optimality is for powers of the specified linear determinant.
  It is not a claim that no smaller denominator depending on nilpotent source
  coefficients can exist.
- Source-jet observables have coefficients independent of the source
  parameters. Formal power-series observables in the nilpotent-source theorem
  may be arbitrary over the coefficient ring.
- Certificate spaces are weighted-homogeneous, or homogeneous in both the
  weighted and ordinary degrees where specified. The evaluation lower bound
  concerns deterministic procedures using scalar values alone.
- Integral interpolation is diagonalized by unimodular changes of basis; the
  displayed factorial diagonal need not be the ordered Smith normal form.
- All general claims have mathematical proofs. The included exact checks
  provide additional validation; no Lean verification of these new results
  is claimed.

## Reproduce the exact checks

Python 3.10 or later, with the standard library only:

```sh
python3 code/run_all.py
```

This runs four independent verification scripts and writes
`verification_results.json`. The supplied report records the successful run
used for this edition. The checks cover:

- 7,303 coefficient positions for implicit systems, including arithmetic
  modulo 4 and 8 and 340 Good-formula indices with a zero coordinate;
- two exact cleared polynomial identities for the coupled rational example;
- complete Bell reconstruction through degree 12, 79 near-diagonal partial
  Bell cases, determinant valuations for primes 2, 3, 5, and 7, and an
  inverse-series coefficient;
- 330 exact instances of Hansen's convolution identity, 252 Touchard shape
  checks, and three counterexamples to the omitted boundary hypothesis;
- the Stirling sandwich for 3,240 pairs through n = 80, its refinement for
  3,003 pairs, and direct enumeration of 26,442 set partitions through n = 9.

The programs use exact integers, rational numbers, and finite residue rings,
not floating-point approximations.

## Build the PDF

A standard TeX Live installation with pdfLaTeX and the packages listed in the
source is sufficient. Run:

```sh
make paper
```

or run `pdflatex -interaction=nonstopmode -halt-on-error
coefficient_calculus_extensions.tex` three times. The extra passes resolve
cross-references and the table of contents. `make check` runs the Python
verification, and `make clean` removes auxiliary TeX files while retaining
the PDF.

## Baseline and review record

The reviewed repository revision is
`734ca6d57353663146439e54b2dacb56b54c7079`; the canonical source Git blob is
`a2ea75ba57d2fc7c2e83eedc81d0c03e8ab37890`. The canonical TeX, rather than the
retained historical PDF, defines the baseline.

`source_provenance.json` gives the complete immutable source URL and path.
`review_notes.md` maps the contribution to stable source labels and records
the limitations of the review. The paper includes full references.

## Files

- `coefficient_calculus_extensions.tex` and `.pdf`: complete paper.
- `code/run_all.py`: reproducible verification runner.
- `code/verify_implicit.py`: implicit systems and inversion.
- `code/verify_weighted_certificates.py`: interpolation and Bell certificates.
- `code/verify_bell_repair.py`: convolution identity and log-concavity repair.
- `code/verify_stirling_bounds.py`: marked-partition inequalities.
- `verification_results.json`: recorded exact-check output.
- `source_provenance.json`: reviewed repository revision and source locator.
- `review_notes.md`: source-to-result map and review qualifications.
- `Makefile`: build and verification commands.
