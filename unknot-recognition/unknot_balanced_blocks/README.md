# Unknot recognition by balanced underpass blocks

This archive contains a research report, its LaTeX source, an exact Python
diagram-to-formula compiler, reproducible checks, and optional Wolfram
Language solver inputs.

## Main result

For a classical one-component diagram with n crossings and b visible
overpasses, the report proves deterministic bit complexity

    poly(n) * (1 + n/b)^{O(b)}.

The sharper instance parameter is

    kappa(D) = min_lambda [
        sum_i ceil(underpass_length_i / lambda) * log2(2*lambda + 2)
    ],

and the bound is poly(n) * 2^{O(kappa(D))}. The block schedule is optimized
exactly within the formal unshortened chain-partition model.

The proof specializes and strengthens the visible-overpass corollary in
ProveIt Report 39. It does not claim worldwide novelty or a polynomial
algorithm for unrestricted diagrams. The displayed b is not the minimum
bridge number of the knot.

## Files

- unknot_balanced_blocks.pdf — full report with proofs and source audit.
- unknot_balanced_blocks.tex — complete single-file LaTeX source.
- code/diagram.py — validated planar rotation-system input and bridge extraction.
- code/block_compiler.py — exact checkpoint optimization and polynomial reduction.
- code/test_*.py — 27 tests, including an independent exact arithmetic oracle
  and exhaustive comparison with 1,093 small chain partitions.
- code/verify_artifacts.py — reproducible tests and rational witness verification.
- examples/*.json — classical diagram examples in the declared input convention.
- examples/*_resolve.wl — optional exact Wolfram Language inputs.
- results/*_formula.json — generated sparse integer polynomial formulas.
- results/trefoil_rational_witness.json — exact nonabelian representation.
- results/verification.json and results/tests.txt — executed check results.
- sources.json — pinned repository references and attachment identity.
- SHA256SUMS.txt — checksums of the delivered files.

## Run the checks

Requires Python 3.10 or later; no third-party Python packages are needed.

    python3 code/verify_artifacts.py

Or run tests directly:

    python3 -m unittest discover -s code -p 'test_*.py' -v

## Generate a formula

    python3 code/diagram.py examples/trefoil.json
    python3 code/block_compiler.py examples/trefoil.json \
        --json results/trefoil_formula.json \
        --wolfram examples/trefoil_resolve.wl

To choose a specific cap, add --lambda 2 (or another positive integer).
Without that flag, the formal degree-dimension proxy is minimized exactly.

The query is:

    EXISTS real variables: F = 0 AND G > 0.

SATISFIABLE means KNOTTED. UNSATISFIABLE means UNKNOT.

The Python code constructs the exact reduction. It does not execute a general
real-feasibility solver. Metadata states solver_executed=false. The theoretical
time bound invokes Renegar's singly exponential existential-real algorithm.

If Wolfram Language is installed, one may run, for example:

    wolframscript -file examples/trefoil_resolve.wl

The export uses exact Resolve and prints UNKNOWN unless a literal Boolean
answer is obtained. Its performance is not asserted to satisfy the theorem's
singly exponential guarantee. The Wolfram calls were not executed as part
of this task.

## Diagram format

A diagram is an object with a crossings list. Each crossing has four incident
edge labels listed COUNTERCLOCKWISE and an over_pair:

    {"edges": [e0, e1, e2, e3], "over_pair": 0}

Opposite positions continue through a strand. over_pair=0 selects positions
0 and 2 as the overstrand; over_pair=1 selects positions 1 and 3.

Every edge label must occur twice. The program validates the connected
rotation system's genus and the number of knot components. Arbitrary PD
tuples from a different convention must be converted before use. An empty
crossings list means one crossing-free circle.

Bridge instructions are chronological. Instruction (j, epsilon) means

    x_out = g_j^epsilon * x_in * g_j^(-epsilon).

A block's word W is the REVERSE chronological product. The polynomial
relation is q_end*W - W*q_start = 0. Repeated seeds must remain shared.

The low-level compile_bridge_data function is useful for synthetic algebra
tests, but arbitrary bridge-word lists have no automatic classical-knot
provenance. Use the validated diagram front end for knot interpretation.

## Rebuild the report

On a standard LaTeX installation:

    sh build.sh

The PDF was compiled using local TeX and font resources and visually inspected.
All mathematical content is in the single .tex file; no external images or
bibliography files are required.

## Interpretation of the attached paper

The supplied manuscript claims O(n^9) ordinary Reidemeister moves suffice
for an unknot. It explicitly does not bound finding its minimizing normal
disc or best batch. Its theorem gives short positive certificates; it does
not by itself give polynomial recognition. The balanced-block decision
proof is independent of the manuscript's new topological lemmas.

## Research and implementation status

The report distinguishes fully specified exponential algorithms, the stronger
displayed-overpass bound, Lackenby's announced quasi-polynomial procedure,
and Musick's separate 2026 polynomial-time claim. It does not certify the
unverified global claims or claim to have rerun all of ProveIt.

The repository was inspected at commit:

    168074f9a1a437d8d88fd193cfa35f30dc11edb6

No repository files were modified or published by this task.


## Binary run lengths

The [scheduling theorem](unknot_balanced_blocks.pdf) gives a smaller exact candidate set and a polynomial approximation scheme for the logarithmic cost proxy on binary lengths. The included compiler uses the exact explicit-diagram procedure. Compressed scheduling alone does not decide a compressed knot.
