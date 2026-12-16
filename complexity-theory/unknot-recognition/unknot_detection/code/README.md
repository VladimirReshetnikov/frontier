# Exact unknot formula compiler and checked two-meridian recognizer

This is a standard-library Python 3 prototype supporting the accompanying
research report. It has two different functions:

1. `profile` and `compile` build **exact formulas for knottedness**. No general
   real-feasibility solver is bundled or invoked. The formula is feasible if
   and only if the validated input knot is nontrivial. A definitive, exact
   `sat` result means `KNOTTED`; a definitive, exact `unsat` result means
   `UNKNOT`. Approximation, `unknown`, timeout, and incomplete compilation
   remain inconclusive.
2. `two-seed` invokes the repository's existing, source-pinned exact
   restricted-class recognizer. It can return either knot verdict when it
   finds a checked derivation from at most two original meridian arcs.
   Exhausted seed search or a resource allowance returns `INCONCLUSIVE`.

The compiler also recognizes the elementary zero-crossing/single-seed case
directly, since a checked one-meridian derivation gives a cyclic knot group.
This direct verdict is recorded separately from `COMPILED` status.

## Quick start

Run from this `code` directory:

```sh
python3 unknot_checkpoint.py profile examples/trefoil.json
python3 unknot_checkpoint.py compile examples/trefoil.json --plan best --output results/my_trefoil
python3 unknot_checkpoint.py compile examples/conway.json --plan all-seed --output results/my_conway
python3 unknot_checkpoint.py two-seed examples/hard_unknot_8.json --uncapped
python3 -m unittest discover -s tests -v
python3 run_corpus.py
```

Inputs use the repository's validated JSON conventions:

```json
{"pd": [[0,3,1,4],[2,5,3,0],[4,1,5,2]]}
```

or

```json
{"braid": {"strands": 2, "word": [1,1,1]}}
```

PD crossings are `[a,b,c,d]` in counterclockwise order. The underpassing
strand joins `a` to `c`; the overpassing strand joins `b` to `d`. Every edge
label occurs exactly twice. The parser checks one component and a spherical
rotation system. `{"pd": []}` means one crossing-free circle. Grids use
`{"rows": [[...], ...]}` with two marked columns per row, bottom row first,
vertical strands passing over horizontal strands. The unmodified parser
also accepts its original `x`/`o` and Montesinos conventions.

## Plans and the exact score

The profiler considers these explicit candidates:

* **All-seed:** all `m` Wirtinger meridians are variables, with formal degree
  `D=1` and `H=2^(m-1)`.
* **Overarcs:** seed every distinct arc that passes over a crossing, then
  propagate original crossing rules. With `b` such seeds, the connected
  underpassing cycle guarantees coverage and `D <= 2(m-b)+1`.
* **Degree caps:** for each power of two from 1 through the first one at
  least `3^m`, fire the first available rule with output degree at most the
  cap; otherwise seed the smallest still-unknown arc. Assigned arcs are
  never redefined. Rule order is crossing order, forward then reverse.

Formal degrees obey `d_target=2*d_over+d_source`. The selector minimizes
the **exact integer** `H=(D+1)^(k-1)`, with ties broken by fewer variables,
smaller `D`, then the all-seed plan. It does not optimize over unseen seed
sets, unsampled caps, or alternative derivation orders. Selection is done
before polynomial expansion; no solver race is implemented or needed.

For `k>=2`, the theorem's bound `poly(c)(D+1)^O(k)` is
`poly(c) H^O(1)`, uniformly. The all-seed candidate ensures the general
`2^O(c)` theoretical bound when an appropriate exact real-feasibility engine
is connected. `k<=1` has the separate direct argument. This prototype does
not turn that theoretical bound into a new general subexponential result.

Plans contain a SHA-256 digest of the canonical validated PD. `verify_plan`
reconstructs the original signed Wirtinger crossings and strictly replays
the acyclic derivation, formal degrees, seed set, variable count, score, and
policy-specific conditions. It does not rerun the greedy search. A valid
plan proves a derivation; it does not by itself prove globally optimal
selection.

## The formula

Every meridian is a unit pure imaginary quaternion, represented by a vector
`v_i` in `R^3`. Fix the first seed to `(0,0,1)` by conjugation. Derive every
nonseed using

```text
R_o(u) = 2 (o dot u) o - u.
```

Impose seed unit-norm equations and **all original crossing relations**,
including those used in the derivation and all unused relations. At a
crossing with overarc `o` and underarcs `u,v`, the four quadratic residuals
before substitution are

```text
o dot (u-v),    o cross (u+v).
```

Conjugation by a traceless unit quaternion is identical for either crossing
sign. The source still records signs and oriented underpassing arcs, and
the derivation checker validates them against the original PD.

`F` is the sum of the squares of every seed-norm and crossing residual.
`G` is the sum of the `x`- and `y`-coordinate squares of the free seed
vectors. The complete formula is `F=0 and G>0`, with `3(k-1)` variables,
`deg(F)<=4D`, and `deg(G)<=2`. The first seed's zero norm residual and every
zero crossing residual are retained as records for coverage auditing.

JSON stores expanded sparse polynomials as lexicographically sorted lists
`[coefficient_hex, exponent_vector]`. Coefficients are exact signed
hexadecimal integers, not floating-point numbers. The zero polynomial is
`[]`. `arc_polynomials` and `residuals` allow the expansion to be audited.
SMT-LIB uses the same expanded `F` and `G`, with shared binary powers and
exact decimal integer numerals. It contains exactly two assertions.

This reduction uses the traceless nonabelian `SU(2)` representation theorem
cited in the report and in the repository's `two_meridian.tex`.

## Resource limits and output meaning

Default compiler allowances are 100,000 monomials per intermediate
polynomial, 5,000,000 monomial products, 262,144 bits per intermediate
coefficient, and intermediate degree 256. They are conservative cooperative
limits, not certified wall-clock or memory ceilings. CLI options can change
each one; `--uncapped` disables them. A cap can stop a polynomial that would
later simplify by cancellation. That remains inconclusive.

An incomplete compile writes no formula pair and returns exit status 2
with `INCONCLUSIVE`. Invalid source data or plan choices return exit status
1 with `ERROR`. A successful compile returns exit status 0 with `COMPILED`;
it has not solved general real feasibility. `--output PREFIX` writes
`PREFIX.json` and `PREFIX.smt2` only after both contents are prepared.

The two-seed command defaults to 5 seconds, two million cooperative work
units, and 10,000 attempted seed sets. `--uncapped` exhausts the restricted
class. Its certificates can be replayed with the vendored
`verify_two_meridian_certificate` function.

## Validation artifacts

The test suite includes:

* 120 exact rational unit-vector reflections checked against independent
  four-component quaternion multiplication;
* 80 independent exact checks of the bilinear crossing residuals;
* an exact nonabelian trefoil representation in `Q(sqrt(3))`, tested against
  all-seed and checkpoint formulas and every retained original relation;
* strict plan tampering/source-binding tests, malformed and link inputs,
  mirrors, relabelings, and crossing permutations;
* degree, coefficient, overarc-coverage, and all-seed score bounds on the
  ten repository examples;
* restricted-class verdicts with independent certificate replay and
  explicit exhaustion semantics.

`run_corpus.py` writes `results/corpus.json` and `results/corpus.csv`, plus
three sample JSON/SMT2 exports. Its compiler budget is deliberately lower
than the CLI default (250,000 products and 50,000 monomials). Capped
compilations remain recorded. Timings are one-shot local observations for
reproducibility; they are not performance comparisons or proofs of any
asymptotic bound. No general solver is run by these tests or experiments.

## Source provenance

`vendor_fastunknot` contains unmodified repository helper files from commit
`731087dd2fbe8113255902f55d74edf727347043`, plus a new minimal initializer.
Its MIT-0 license and the exact Git blob/SHA-256 records are retained in
`vendor_fastunknot/PROVENANCE.json`. The ten named fixtures are from the same
source. The new compiler, profiler, and tests are separate from those
vendored helpers; no repository changes have been pushed.
