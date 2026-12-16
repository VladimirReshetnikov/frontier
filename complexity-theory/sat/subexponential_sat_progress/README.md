# Subexponential SAT below ten per literal

Research report prepared for Vladimir Reshetnikov, 14 December 2026.

## Deliverables

- `subexponential_sat_progress.pdf`: the compiled paper.
- `subexponential_sat_progress.tex` and `sections/`: complete LaTeX source.
- `code/`: exact certificate checkers, the constraint-network compiler, and a small-instance semantic verifier.
- `data/`: the fixed rational rectangular envelope and cyclic contraction seeds.
- `results/`: receipts from the checks actually executed.
- `provenance/sources.json`: pinned primary sources and source hashes.
- `PROOF_STATUS.json`: machine-readable scope and proof status.
- `INTEGRATION.md`: suggested placement and dependency notes for ProveIt.

## Main results

Let L be the number of variable occurrences. Exact counting for arbitrary-width
CNF, and more generally ordered deterministic constraints with polynomially many
states and polynomial-time transition and acceptance queries, has a cached
algorithm with time and space

    poly(input length) * 2^((C + o(1)) L / sqrt(log_2 L)),
    C = (pi / ln 2) * sqrt(24201 / 5000)
      = 9.9713983262616851208...

A separate polynomial-space algorithm has time coefficient
16.519852651584044..., with the same occurrence normalization. At the original
normalized-network maximum-degree premise s^(1/12), its coefficient is instead
16.568433537656361.... The stronger occurrence result follows from a compiler
whose degree is polylogarithmic, so it satisfies the s^(1/14) premise used for the
smaller streamed coefficient.

These are improvements to explicit leading upper bounds. They neither improve
the square-root logarithmic denominator nor provide a new worst-case
variable-based order for unrestricted-density SAT. They do not establish a
practical speedup or an optimal constant.

The paper proves the rectangular bit-model bridge, a cyclic norm certificate,
fully paid recursive schedules, exact state/equality splitting, and consequences
for weights, score polynomials, witnesses, and sparse cores with a small tail of
long clauses. The new multiplication theorem is used for exact polynomial
arithmetic; its effect is on the polynomial arithmetic factor.

## Reproduce the finite checks

Requirements: Python 3 and a C++17 compiler named `g++`. No third-party Python
packages, numerical optimizer, network access, or theorem prover are required.

From this directory run:

```sh
python3 code/run_all.py
```

The runner checks the rational hull, cyclic portfolios, both schedules, the
compiler semantics, and coefficient packing. It writes fresh receipts under
`results/`. The C++ program uses exact bounded integer arithmetic for the large
finite support maxima; the Python checker independently reconstructs attaining
witnesses. Schedule checks use rational enclosures, with no floating-point
comparison deciding an inequality. Small network contractions are evaluated by
exhaustive enumeration only to check compiler semantics.

The submitted run passed all six checkers. See the paper's verification section
and `results/replay.json` for the precise scope.

## Build the paper

With Tectonic installed:

```sh
tectonic subexponential_sat_progress.tex
```

A standard LaTeX installation with PDF output also suffices. Run it enough times
to resolve cross-references. The precomputed PDF figure is supplied. Regenerating
the optional figure with `python3 code/plot_backend.py` requires Matplotlib; it is
unnecessary for either verification or compilation.

## Proof and implementation boundary

The unbounded mathematical proofs use the cited Cauchy-Hermite contraction,
entropy, and streamed-flag interface, together with the current rectangular
matrix exponent theorem and integer multiplication theorem. Their exact source
versions are recorded in the provenance manifest. No additional unproved
improved-contractor hypothesis is introduced.

The complete upstream Lean projects were not rebuilt, and the new proofs have
not been formalized in Lean or Rocq. The finite checkers certify the new data and
inequalities; they do not reprove the imported theorems.

This archive is not a complete implementation of the asymptotic SAT engine. It
contains an actual exact compiler and the finite certificate machinery, but does
not supply practical bilinear schemes attaining the limiting matrix exponent or
the full inherited deformation/recovery engine. Uniformity is proved by fixed
effective preprocessing in the paper. Its constants may be very large.

Claims of improvement refer to the inspected ProveIt sources. No exhaustive
global-priority claim is made for the standard state-splitting,
inclusion-exclusion, or coefficient-packing identities.

## Archive integrity

`MANIFEST.sha256.json` records the SHA-256 hash and size of every delivered file
except itself. The archive omits temporary binaries, caches, and TeX logs.
