# The two M26 quartics

All coordinates are nonnegative integers. The files give the following relations.

| Files | Free parameters | Existential coordinates | Exact projection |
|---|---|---:|---|
| `event_time*.json` | `time` | 462 | M26 beeps on the transition taken from the configuration at `time`. |
| `event_rank_time*.json` | `time`, `rank` | 621 | That transition is the `rank`th beep, with the first beep numbered 1. |

Each `.expanded.json` is a complete sparse polynomial. In its `terms` list, an entry `[c,i,j]` contributes the monomial `c*x_i*x_j`. The indices refer to the zero-based order of the `variables` list. Repeated indices denote powers, and `[c]` contributes a constant. Add the entries and set the result equal to zero.

The other two JSON files give the same quartics as sums of squares. Their monomials use variable names directly. Each inner list of monomials is one residual polynomial. Square each residual and add the squares.

| Polynomial | Residuals | Expanded monomials | Smallest coefficient | Largest coefficient |
|---|---:|---:|---:|---:|
| Event time | 320 | 2,403 | −106 | 260 |
| Event rank and time | 429 | 3,055 | −106 | 438 |

## Checking the files

With Python 3.10 or later, run the commands from this directory.

```sh
python3 check_equations.py
python3 generate_equations.py --out regenerated
```

The first command checks the released bytes against regeneration, monomial structure, expanded values at sample assignments, two complete small Pell certificates, binomial digit and parity identities, and 65 bounded M26 traces. The trace checks work with the tape and head masks directly and include corrupted traces as negative controls. They reproduce exactly the four events at 11, 15, 55 and 59 in times 0 through 64. The complete Pell witnesses for a full M26 computation grow well beyond practical memory. The proof in the accompanying paper establishes their existence.

## Reading the generator

- `build` constructs the tape and head identities and enforces a beep in the final row. If rank is requested, it also computes the number of set bits in the marked arm by the 2-adic valuation of a central binomial coefficient.
- `System.choose` extracts a base digit of a power to represent a binomial coefficient. Lucas's parity criterion encodes all 52 bit-inclusion constraints together.
- `System.power` implements the positive-base, positive-index cases of the Pell formulas in ProveIt. To compute an arbitrary nonnegative exponent e it tests b*m = b^(e+1). All the bases in this construction are positive. Equality, inequalities, norm, congruence, and divisibility use natural-valued auxiliaries and residuals of degree at most two.
- `expand` squares the residuals, combines like terms, removes zero coefficients, and orders the monomials. The split representation of integer quotients gives infinitely many witness tuples in every occupied fiber. The event information is in the time and rank projections.

## Exact source revisions

The public transition table and marked event are copied from [Mira-Cult/math at 6fddf84c](https://github.com/Mira-Cult/math/tree/6fddf84c6226bd97000bea7c78d4a815349c88b9/turing-machines/pa-independent-beepers/machines/M26). The generator checks both files against the upstream SHA-256 hashes.

The exponent and binomial formulas correspond to these modules of ProveIt at commit `93eae19f8fe472461fda43005e46a91088334511`.

- [PellRepresentation.lean](https://github.com/VladimirReshetnikov/ProveIt/blob/93eae19f8fe472461fda43005e46a91088334511/Computability/DiophantineConsistency/Lean/DiophantineConsistency/PellRepresentation.lean)
- [PowerRepresentation.lean](https://github.com/VladimirReshetnikov/ProveIt/blob/93eae19f8fe472461fda43005e46a91088334511/Computability/DiophantineConsistency/Lean/DiophantineConsistency/PowerRepresentation.lean)
- [FactorialRepresentation.lean](https://github.com/VladimirReshetnikov/ProveIt/blob/93eae19f8fe472461fda43005e46a91088334511/Computability/DiophantineConsistency/Lean/DiophantineConsistency/FactorialRepresentation.lean)
