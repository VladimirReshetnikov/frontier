# Proof and implementation status

## Mathematical inputs

The paper imports the normalized Boolean tensor-network contractor and
its polynomial-space bound from the cited ETH manuscripts. It imports
the sharper Cauchy-mode, packing, precision and recursive-entry
interfaces from the cited ProveIt refinements. The primary matrix
backend uses the current square exponent upper bound 9/4 and half-width
endpoint upper bound 2. Only upper bounds are needed. The previous
rectangular backend is separately used for the control certificate.

The sources were inspected at the commits in `source_manifest.json`.
The OpenAI manuscript's general bound and its formalization scope have
different powers of log log n; the paper states them separately. The
new results use the manuscript contraction interface. An external
repository's existence is not represented as a local kernel check.

## New proofs in this paper

| Claim | Argument | Executable support |
| --- | --- | --- |
| SAT in cycle surplus | Count-preserving equality splitting; Boolean core elimination; connected block partition; deterministic half cut; imported contractor | Direct SAT comparisons on small normalized formulas |
| Exact core invariant | Each merge over h common edges adds h to the sum of height bounds while deleting h edges | Exact integer reductions and direct model counts |
| Digit-polynomial recovery | Degree and coefficient bounds before modular arithmetic; exact recovery followed by integer evaluation | Weighted networks, endpoint values and carries |
| Implicit power-sized blocks | Enumerate internal edge bits for a specified boundary assignment; charge entry time and scalar work; retain beta in the global budget | 550 entry comparisons; the asymptotic query and space proof is in the manuscript |
| New local contraction bound | Complete time/storage supports; triple-coupled norm inequality; 35 cyclic orbits | Exhaustive arbitrary-integer maxima and recorded witnesses |
| Complete time and space constants | Imported entropy estimate plus explicit schedule; all ancestor cache costs and terminal routes charged | Rational interval checks and exact packing inequalities |

The graph arguments are general mathematical proofs. Small-instance
testing is used to check the reference implementation, not to infer
universal theorems. The support maximum is a genuinely finite exhaustive
calculation, combined with the analytic proof of the scheduling gates.

## What the software contains

The reference compiler explicitly materializes small tables and uses
direct enumeration in its test harness. It also provides a single-entry
query implementing the implicit-block enumeration argument. It does not
implement the imported subexponential contractor, construct its Cauchy
modes, or implement the imported matrix multiplication schemes.

The large-block polynomial-space theorem is proved by invoking the
source's permitted entry-query interface. Materializing all those large
tables would not establish the stated polynomial-space algorithm; the
paper explicitly avoids doing so.

The cyclic verifier reconstructs its plans from the seed rather than
trusting a list of numerical outputs. It enumerates all support triples
up to a checked symmetry, and uses integer/fraction arithmetic for all
acceptance conditions. Numerical approximations are for display only.

## Meaning of the comparisons

The primary cached pair is simultaneously valid for one selection rule:

`(C_T, C_S) = (10.137687744571215..., 9.810665559262466...)`.

The control pair and lower-memory pair describe separate algorithms:

- previous backend control:
  `(10.160206512083237..., 9.832457914919262...)`;
- lower-memory selector:
  `(10.179927647795445..., 9.513951072706023...)`.

Time from one row is not combined with memory from another row.
Polynomial-space bounds have unspecified O-constants and are also
separate from these cached bounds.

The coefficients compare the explicit upper bounds in the reviewed
corpus. They are not claims about the hidden constants of every possible
algorithm, practical solver speed, or globally optimal contraction
plans. Novelty is claimed relative to the reviewed corpus, not for the
classical graph ingredients in isolation.

## Limits of the result

No unrestricted improvement to the general variable-only
`n log log n / sqrt(log n)` exponent order is proved. In particular, the
paper does not obtain a worst-case `2^{O(n^{1-epsilon})}` SAT solver.
Cycle surplus can exceed the number of variables, so the inherited
variable-only algorithms remain useful alternatives.

The faster integer multiplication theorem improves polynomial arithmetic
overhead in core elimination and scalar products. It does not by itself
reduce the SAT mode-counting exponent. The source's conditional
multiplication lower bound assumes variable-count Weak ETH, which is
distinct from ordinary ETH and compatible with the supplied
subexponential SAT theorem.

No Lean/Rocq formalization or proof-assistant rebuild is included.
