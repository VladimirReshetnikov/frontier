# Exact finite certificate demonstration

The companion program `finite_certificate.py` implements exact checks on a finite collection of supplied Gaussian rational polynomials. Its example is deliberately artificial. **The coefficients in `synthetic_examples.json` are hand chosen polynomials, not Dirichlet L-function tables, and selecting 23 in that example provides no evidence for the existence of the analytic auxiliary twist.**

The program demonstrates the arithmetic interface needed by a bounded search: complete candidate records, exact Horner values and derivatives, rational comparisons, and the least successful prime. The accompanying report supplies the mathematical blueprint and distinguishes its unformalized existence input from this finite check.

## Run the demonstration

Use Python 3.10 or newer; only the standard library is required. From this directory run:

```sh
python3 finite_certificate.py synthetic_examples.json --output synthetic_result.json
python3 -m unittest discover -s . -p 'test_*.py' -v
```

The first command prints `status=found selected_prime=23`. Without `--output`, the complete JSON audit report is printed to standard output. Exit status is 0 when a passing prime is found, 1 for a well-formed complete input with no passing prime, and 2 for a schema, completeness, or file error.

The checked fixture uses `q=8`, `a=7`, `D=31`, `B=4`, `M=1`. The complete candidate list is 7, 23, 31. Four nominal slots are required, including a slot called `principal_slot`, and three nodes are required. Candidate 7 has an identically zero polynomial in one slot, so it fails. Every row for candidate 23 passes; one constant is exactly 1/2, which is the inclusive boundary 2/B. Candidate 31 has records but is explicitly reported as not evaluated because the first passing candidate has already been found.

The slot labels and nodes in this example are artificial. In particular, naming a slot `principal_slot` does not establish any relationship to an arithmetic character.

## Exact comparisons

At each node z, the code computes the polynomial value and derivative together by Horner's recurrence. A coefficient list `[c0,c1,...,cn]` represents

\[
P(z)=c_0+c_1z+\cdots+c_nz^n.
\]

Starting with `value=0`, `derivative=0` and visiting coefficients in reverse order, one step is

```text
derivative := derivative * z + value
value      := value * z + coefficient
```

Every operation uses `fractions.Fraction`; there is no floating point calculation. If the exact value is `(u+iv)/E` with E positive, the certificate margin test is

\[
|P(z)|\ge 2/B
\quad\Longleftrightarrow\quad
4E^2\le B^2(u^2+v^2).
\]

For derivative `(x+iy)/F`, the slope test is

\[
|P'(z)|\le M
\quad\Longleftrightarrow\quad
x^2+y^2\le M^2F^2.
\]

Both comparisons include equality. The JSON audit records the exact integers on the two sides, along with the exact complex values. The lower comparison concerns the modulus itself; confusing it with a lower bound on the squared modulus changes the predicate.

## Input schema

`schema_version` must be 1, and `data_kind` must be a nonempty string. The demonstration uses `artificial_polynomial_example`. Optional metadata is documentary and does not enter the checks.

| Field | Required meaning |
|---|---|
| `parameters.q` | Positive integer modulus. |
| `parameters.a` | Least nonnegative residue, coprime to q. |
| `parameters.D` | Nonnegative inclusive prime bound. |
| `parameters.B` | Positive integer denominator; tested margin is exactly 2/B. |
| `parameters.M` | Nonnegative integer derivative cap. |
| `required_slots` | Nonempty list of distinct slot names, defining every slot to be checked. |
| `required_node_ids` | Nonempty list of distinct node names, defining every node to be checked. |
| `nodes` | Exactly one `{id,z}` record for each required node. |
| `candidates` | Exactly one `{d,tables}` record for every prime d at most D in the residue class. |
| `tables` | Exactly one `{slot,coefficients_ascending}` record for each required slot of that candidate. |

A Gaussian rational is written as

```json
{"re": [3, 4], "im": [-1, 8]}
```

and represents 3/4 minus i/8. Each rational must be a two-element list consisting of an integer numerator and a strictly positive integer denominator. Booleans and floating point values are rejected. Nonreduced fractions are accepted and normalized exactly. Each polynomial must have at least one coefficient; a zero polynomial is a single zero coefficient.

The parser rejects duplicate JSON object keys, duplicate candidate records, duplicate slot records, duplicate node records, missing requirements, unexpected candidate primes, and any missing or extra slot or node relative to the requirement lists. Candidate order in the input does not control selection: the code independently enumerates admissible primes in increasing numerical order.

This version deliberately requires all candidate records up to D, including candidates after a successful one. It validates completeness before evaluating the search predicate. A future streaming format could allow a verified initial segment ending at the first hit, but it would need a separate completeness contract. An absent earlier candidate must never be interpreted as having failed.

The requirement lists themselves are explicit inputs. Their completeness relative to a mathematical family of characters or a geometric certificate net must be established by an exporter or a proof; the checker cannot infer that mathematical meaning from names.

## What is checked, and what remains to connect

The selection predicate is the finite conjunction

\[
\operatorname{prime}(d)\ \land\ d\le D\ \land\ d\equiv a\pmod q
\ \land\
\bigwedge_{o\in\mathcal O}\ \bigwedge_{z\in\mathcal N}
\bigl(|P_{d,o}(z)|\ge 2/B\ \land\ |P'_{d,o}(z)|\le M\bigr).
\]

The algorithm chooses the least successful d or returns `no_passing_prime`. It neither assumes nor proves that a successful candidate exists for arbitrary input. The finite loops, bounded primality check, integer operations, rational representation, and first-hit selection can be encoded by primitive recursive functions. This Python implementation is an executable illustration, not a Lean derivation or an extraction from one.

For an actual application to the pinned iPRA project, additional connections are necessary:

1. Export each actual `ownTable` for the selected certificate stage, with the full list of original-character twist slots. The source describes its common coefficient representation as descending; this interchange format is explicitly ascending. A verified adapter must account for that order and for the source's rational coding.
2. Use the correct shifted coordinates: the retained Taylor table evaluates at z, while the physical L-function variable is `s=z+anchor J`.
3. Prove that the finite rational node list covers the intended rectangle at the prescribed radius. The demonstration checks only the listed nodes; it has no box-covering claim.
4. Apply the existing iPRA stage coherence, slope, Lipschitz, and rational margin-transfer derivations to transport a certificate margin 2/B to later-stage rows of margin 1/B. This is where the fixed B, source guard, shifted-disk geometry, and mesh-independent cap matter.
5. Supply the missing iPRA bounded-existence derivation proving that at least one candidate passes. A quantitative analytic argument in ordinary mathematics alone does not produce that derivation.

Choosing the certificate net after B is compatible with the intended order of choices: B remains fixed before the eventual continuation mesh and precision. The checker itself accepts a fixed B and a fixed node list and makes no claim about how they were obtained.

## Validation coverage

`test_finite_certificate.py` contains 22 tests. They cover the first-prime rule, candidate ordering, inclusive D, exact complex Horner differentiation, the inclusive modulus and derivative boundaries, the correct squared inequality, the stronger 2/B threshold, a derivative failure despite a large value, a failure occurring only in the final slot and final node, missing and duplicate candidates/slots/nodes, forbidden empty requirement lists, invalid denominators, and duplicate JSON keys. All 22 pass for the supplied version.

`synthetic_result.json` is the exact output produced by running the demonstration. No Lean project was built for this artifact, and neither Lean toolchain was changed.
