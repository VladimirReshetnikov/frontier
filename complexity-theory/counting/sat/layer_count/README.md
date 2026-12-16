# Counting satisfying assignments of shallow circuits

[Topic](../README.md) · [Paper](layer_count.pdf) · [LaTeX source](layer_count.tex) · [Overview](../../../complexity-overview.pdf)

Theorem 10.1 extends the one-layer bound to signed scores. See its applications to [degree caps](../../graph-algorithms/bounded_degree_counts/README.md) and [coloring](../../graph-algorithms/split_polar_counts/README.md).


Research manuscript dated 13 December 2026. Read [the paper](layer_count.pdf) or build it from the single [LaTeX file](layer_count.tex). The diagrams and bibliography are embedded in the source.

## Main result

Theorem 1.1 gives a deterministic exact counting algorithm for shallow Boolean circuits with unrestricted AND and OR wiring, relative to the two paper theorems specified in Section 2. There is also a variant for one fixed prime-power modulus with a separate charge for modular input occurrences. All the asymptotic algorithms in the manuscript use polynomial space.

- Section 1 states the bounds for circuits, arbitrary-width CNF and growing-domain constraints.
- Sections 2–4 specify the two external inputs and prove the auxiliary tests and arithmetic identities.
- Sections 5–7 construct the request expansion, show why its auxiliary queries are well founded, and account for time and space.
- Sections 8–9 cover graph problems, set systems and the low end of the violation distribution.
- Section 10 gives worked examples, verification details and open problems.

The claims are research results proposed for scrutiny. The reductions have not been formally verified. See [sources.md](sources.md) for source revisions and the distinction between the SAT statements and the computational interfaces used here.

## Reproduction

Use a POSIX shell, Python 3.10 or later with the standard library, and assertions enabled. The supplied run used Python 3.12.16. To rebuild the paper use Tectonic with its TeX bundle or a full TeX Live installation including TikZ and Latin Modern. The supplied PDF used Tectonic 0.17.0.

Run these commands in the extracted directory.

```sh
make hashes
make check > reproduced.txt
diff -u checks.txt reproduced.txt
make paper
```

The hash check applies to the files as distributed. Recompilation may change PDF metadata or pagination. The Makefile uses sha256sum for the hash target. Without Make, run the following.

```sh
python3 -B circuit.py
python3 -B checks.py
python3 -B stress.py
tectonic layer_count.tex
```

## What the checks do

| File | Scope |
| --- | --- |
| circuit.py | Compares greedy test scores and the signed expansion at every mask and input against explicit truth tables. |
| checks.py | Tests finite differences, truncation, binary coding of links, base conversion, clique identities and the pivot formula. |
| stress.py | Runs seeded mixed circuits through depth six and builds an interval classifier using exact rational scores. |
| checks.txt | Complete reference transcript for the three programs in that order. |
| SHA256SUMS | Digests of the other distributed files. |

The programs are small-instance mathematical models. They enumerate masks and terms that the theoretical algorithm contracts implicitly. The checks do not implement or benchmark the external fast contraction routine, the sparsification algorithm or the large distance-code construction. The small circuit tests use the original conjunction as one leaf, a finite family of singleton and pair checks, and explicit lower tables. These choices make it possible to test the identities independently.

## Circuit notation in the scripts

A positive index is a one-based reference to a signal in the next layer. A negative index denotes its complement. A layer is a list of gates, with the single output layer first. A gate written as `('c', clauses)` computes an AND of ORs. A gate written as `('m', allowed, terms)` computes a sum of Boolean products and tests its residue modulo q against the set allowed. For example this runs the three-clause example in Section 10.

```python
from circuit import examples, simulate
histogram, diagnostics = simulate(*examples()[0])
assert histogram == [0, 1, 2, 1]
```
