# Exact uniform sampling from projected solutions

[Topic](../README.md) · [Paper](perfect_projection.pdf) · [LaTeX source](perfect_projection.tex) · [Overview](../../../complexity-overview.pdf)

Use [positive spectra](../fiber_spectra/README.md) when deterministic counts or indexing are required. This sampler avoids any small-diversity promise.


The manuscript is in perfect_projection.pdf. The complete LaTeX source and bibliography are in perfect_projection.tex. The theorem and section numbers below refer to this edition.

## Results

* Theorem 1.1 characterizes the expected number of arbitrary-witness or decision queries required to produce a batch of independent uniform draws from a hidden set. Both upper bounds allow restrictions computed by linear-size Boolean circuits. Sections 2 through 9 give the proof.
* Theorem 10.1 gives a nonnegative unbiased estimator for the size of the set with a controlled relative second moment. Sections 10 and 11 prove it.
* Sections 12 and 13 give the projected CNF, circuit image and connected vertex set applications. Their running times depend on the external deterministic theorems identified there. The oracle results are independent of those theorems.
* Section 14 works through an asymmetric five-point example. Section 15 compares related results and states limitations.

## Run the checks

Use Python 3.10 or later with assertions enabled. The scripts need only the standard library. From this directory run

```sh
python3 verify.py
python3 verify_count.py
python3 projected_cnf.py
```

The included transcripts are checks.txt, count_checks.txt and cnf_checks.txt. The exact identities are reproducible across versions. The illustrative pseudorandom streams can depend on Python's implementation. The fixed seeds serve regression testing only.

* sampler.py implements nested cells, the one-query isolation coin, the race and odds factory, the optional finite exit, batching, and the decision reduction. The default random source is SystemRandom. The oracle methods must implement the precise semantics below.
* counter.py implements the five-depth median, dyadic continuation tests, and depth-first recomputation for unbiased counting. The integer argument r is the number of repetitions before averaging.
* verify.py compares two independent finite probability calculations, tests walk identities and the finite exit, recovers witnesses by decisions and runs seeded examples.
* verify_count.py enumerates every refining hash through width two, partitioning the ticket space into dyadic intervals. It also verifies scale moments through width three.
* projected_cnf.py includes an elementary DPLL solver for small examples. Visible variables are specified by their positive variable numbers in order from the least significant output bit. Each added gate is constrained in both directions. This file also runs the projected SAT checks.

## Small example

```python
from sampler import Sampler, FiniteOracle
from projected_cnf import example
from counter import CounterByDecisions

sat = example()
print(Sampler(3, sat.ask).sample(4))

yes_no = FiniteOracle([0, 1, 2, 3, 4], decision=True)
print(Sampler(3, yes_no.ask, decision=True).sample(4))
print(CounterByDecisions(3, yes_no.ask).estimate(200))
```

The sampler returns a list of draws with replacement or None if the set is empty. The estimator returns a Fraction. A visible point is an integer from 0 to 2**n - 1. A search callback ask(cell) returns a matching point or None. A decision callback returns a Boolean. Cell.contains specifies the predicate. Hash row zero gives the least significant target bit. The skip field excludes the entire projected point. Hidden completions must never be treated as distinct visible points.

## Scope

The programs illustrate the reductions with dense binary-row hashes and small oracles. They have the correct probability laws under ideal fresh bits. They do not implement the asymptotically linear hash circuit family, the deterministic counting machine from the formal-math repository, or the connected-set optimizer. The manuscript gives the needed constructions or source locations. No empirical speedup, formal verification of this manuscript, or independent reproduction of the external solvers is claimed. A timer that interrupts and restarts individual trials may bias the sample.

## Rebuild

With a standard TeX Live installation including the Palatino fonts, TikZ and the LaTeX extra packages, run

```sh
pdflatex -interaction=nonstopmode -halt-on-error perfect_projection.tex
pdflatex -interaction=nonstopmode -halt-on-error perfect_projection.tex
```

Use a third pass if references need updating. No shell escape or bibliography processor is needed. Run `sha256sum -c SHA256SUMS` to check the packaged files before rebuilding.
