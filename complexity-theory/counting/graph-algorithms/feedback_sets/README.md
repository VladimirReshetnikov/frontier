# Counting feedback vertex sets in subexponential parameterized time

The paper is feedback_sets.pdf. Its standalone source feedback_sets.tex includes the figure and references. Theorem 1.1 is the time bound. Theorem 1.2 is the disjoint reduction, which does not need either of the contraction inputs. Section 2 states the external results, and sources.md identifies the exact files and the comparison papers.

## Running the checks

Use Python 3.10 or later with assertions enabled and no third-party dependencies. From this directory run

```sh
python3 -B verify.py
python3 -B count.py junctions.json --check
python3 -B count.py junctions.json --independent --check
python3 -B count.py signed.json --check
```

The first command reproduces checks.txt. The last three outputs should be

```text
[0, 0, 4, 49, 211, 494]
[0, 0, 4, 14, 16, 13]
[0, 0, 12, 52, 26]
```

Alternatively, run `make check` with a POSIX shell, Make and diff. The long-cycle tests include formal polynomial inversions and may take a while. Random test instances are seeded. Python versions with different pseudorandom sampling behavior may produce different branch statistics.

## Small-instance counter

The JSON driver is a reference implementation of the graph reduction. It takes a proposed feedback vertex set X, validates that its removal leaves a forest, and enumerates the smaller weighted configurations with a direct forest test. The fast asymptotic contraction algorithms and the approximation step are external to the programs. Use small reduced instances. The optional direct check enumerates all original subsets, so omit it for large n.

- n is the number of vertices, numbered 0 through n-1. k is the deletion budget, between 0 and n.
- X is a list of vertices whose removal leaves a forest. It is a structural aid. Its members remain available for either state. The size bound in the paper uses at most 2k vertices in X.
- edges is a list with one entry per undirected edge, endpoints u < v. The form [u,v] uses unit weights. The form [u,v,w00,w01,w10,w11] sets the four signed integer factors explicitly. State 0 is deleted and state 1 is kept.
- weights is optional. It contains n entries. Each entry is an integer deletion weight with kept weight one, or a pair [deleted,kept] of integer weights. Both default to one.
- d is an optional integer of at least two controlling the branching thresholds. The examples choose it for small-instance tests. The paper specifies its asymptotic value.
- The --independent flag sets every edge's 00 entry to zero. The --check flag also compares the result to direct enumeration. Each output list is indexed by deletion count starting at zero.

The reference code is intentionally simple. Its polynomial class uses shared truncation limits for a single run, so do not run different instances concurrently in the same interpreter. The recursive branch iterator targets small cases and can encounter Python's recursion limit on large reductions.

## What is tested

- branches.py implements the binary trigger and link procedures, computes lowest common ancestors by ancestor lists, and builds the pieces.
- model.py evaluates tree messages in the truncated ring, factors and merges parallel connections, and eliminates low-degree vertices. It evaluates the remaining forest constraint directly.
- verify.py tests the branch properties, the signed formula on multigraphs, the grouped sign calculation, two suites of weighted reductions, two explicit graph examples and long cycles. The two suites reuse an initial random state, so some graph cases repeat.
- count.py is a JSON front end. The example inputs are junctions.json and signed.json.

The checks do not establish the proof or a practical speedup. The manuscript has not been formally checked or peer reviewed.

## Rebuild and integrity

Run `sha256sum -c SHA256SUMS` in this directory before rebuilding to verify the original files. Run `make paper` with Tectonic or `make pdflatex` with a full TeX Live installation including Latin Modern, AMS, mathtools, microtype, PGF/TikZ, booktabs, tabularx, enumitem, fancyhdr, titlesec, needspace and hyperref. No bibliography processor, shell escape or external figure is needed. Engine, font and metadata differences can change the generated PDF bytes.

