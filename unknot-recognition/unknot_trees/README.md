# Unknot recognition by counting open resolutions

Research manuscript and executable experiments, 12 December 2026.

Start with [unknot_trees.pdf](unknot_trees.pdf). The single source
[unknot_trees.tex](unknot_trees.tex) includes the bibliography and both
vector figures. The graph proof uses [verify_bound.py](code/verify_bound.py)
for the local inequalities. The research claims have not been independently
reviewed or formally verified.

## What the bounds mean

For an expanded classical one-component diagram with c crossings, let T
be the spanning-tree count of the unsigned checkerboard graph. The paper
gives a deterministic algorithm in polynomial(c) times T to the power
omega over F2 plus any fixed positive slack. It gives a second, zero-error
algorithm with expected time T squared times a subexponential overhead
in c. The proposed planar bound is T <= beta^c where
beta = sqrt(27/8) (80/81) (728/729)^2. This gives the rounded-up time
bases 3.79741 deterministic and 3.27416 in expectation, using the
all-fields 9/4 multiplication bound for the first one. These are upper
bounds. The paper treats faster announcements and the move-count
manuscript separately. The provided implementations prioritize verifiable
small examples and use different low-level algorithms from the time proofs.

## Running the code

Use Python 3.10 or later with its standard library. The checks were run with
CPython 3.12.16. Run from this directory with assertions enabled.

    python3 code/detect.py examples/conway.json
    python3 code/detect.py examples/hard_unknot_8.json --block 4 --krylov --debug
    python3 code/bridge.py examples/grid_scrambled_unknot.json --smt trial.smt2
    python3 code/verify_bound.py
    python3 code/check.py
    python3 code/check_bridge.py
    sh build.sh

The build uses pdfLaTeX with Latin Modern, AMS, TikZ, booktabs, hyperref,
microtype, tabularx, enumitem, fancyhdr and geometry. No BibTeX, network
or external figures are needed. Verify the original unpacked files before
rebuilding with the following command.

    sha256sum -c SHA256SUMS

- **detect.py** validates input and performs a full connected-suffix scan.
  It uses a greedy construction for the order and elementary cancellation.
  The result field rank is unreduced total mod-two homology dimension.
  Exactly two means UNKNOT. A malformed input raises an error.
- **--block r** also partitions the scan order into consecutive groups of
  at most r crossings if more than r are available. It joins the local
  minimal complexes, runs binary elimination and compares the verdicts.
  The function blocks also accepts arbitrary nonempty partitions. The
  code materializes packed columns, so the paper's sparse storage bound
  does not apply. Very small blocks can make these tests expensive.
- **--krylov** runs the additional extension-field test on those joined
  columns. It uses fresh randomness in the command-line mode. The
  regression harness uses fixed seeds. Ten unsuccessful trials trigger
  binary elimination. The paper analyzes uncapped random retries.
- **--debug** checks square-zero identities during the scan and on the
  glued columns. Large examples can exhaust resources. An interruption
  has no mathematical meaning.
- **bridge.py** runs the supplied one/two-seed shortcut and generates
  the spaced seed plan from Proposition 15. An optional new SMT-LIB
  file contains the two real constraints with shared expressions.
  SAT would imply KNOTTED and exact UNSAT would imply UNKNOT. No
  general real solver is bundled or was run. INCONCLUSIVE means the
  restricted shortcut did not decide the knot.
- **verify_bound.py** certifies the real-variable intervals in Sections 7
  and 8 using rational arithmetic. It needs no input data and should
  reproduce results/inequalities.txt. It verifies the numerical estimates,
  leaving the mathematical reductions to the reader.
- **check.py** compares the two calculations with a direct enhanced cube
  on small cases, tests random partitions and matrix conjugations, and
  regenerates results/corpus.json. The two 938-dimensional field tests
  may take a few minutes in pure Python. **check_bridge.py** compares
  arc data with a second Wirtinger construction and uses corpus.json.
  Results and sample SMT-LIB exports are under results/.

## Input and provenance

A JSON diagram can specify pd as an array of counterclockwise crossing
quadruples of integers. Opposite slots 0 and 2 pass under slots 1 and 3.
Every edge label occurs twice. The empty array in the pd field means
one crossing-free circle. The examples also show braid and grid inputs.
The complexity variable always counts crossings of the expanded diagram.

The examples and the original parser and two-seed helpers come from
the supplied 2 December ZIP. Two more Python modules were fetched from
the ProveIt path revision listed in sources.json. See code/vendor/LICENSE
and code/vendor/PROVENANCE.json for provenance and license details.
The report is self-contained apart from the cited results and the
included inequality certificate. It does not redistribute the input papers.
