# Deterministic subexponential algorithms for long paths, cycles and detours

The paper proposes a deterministic time bound of 2^{O(k log log k / sqrt(log k))} n^{O(1)} for four undirected problems. A path on k vertices may have free endpoints. With prescribed endpoints, the two objectives are length at least k and length at least the distance plus k. The cycle objective is length at least k.

The paper uses either one of two external computational results. Section 2 states the Boolean contraction input and Section 11 gives the alternative using integer clique evaluation. Appendix A provides the graph decomposition proof used in the applications. The accompanying source notes identify the comparison papers and the computational inputs.

## Reading the argument

- Sections 3 and 4 explain the canonical witness and the use of a separate sparse graph for every excursion length.
- Sections 5 and 6 bound the total cost of active positions and treat clusters whose interfaces would be too large for the contraction.
- Sections 7 and 8 give the signed connectivity test, bit encoding, precision, worked example and algorithm.
- Sections 9 and 10 derive the applications and give a separate reduction for Longest Detour.

## Files

- `long_paths.tex` is a standalone source, including the figures and bibliography. `long_paths.pdf` is the compiled paper.
- `ports.py` models the signs, subset decoder and clustered forest lists.
- `excursions.py` implements a small length layer with Vandermonde vectors, cut rows, and conditional frequencies over retained unions.
- `verify.py` runs the main checks. `hierarchy.py` tests exterior matching queries and lifting of first witnesses through a binary tree of subgraphs.
- `table_example.py` multiplies the local entries in Section 8.3 and restores the two permutation signs. It sums all 4,096 assignments for each choice of enabled options.
- `detour.py` is an executable version of the distance reduction using exhaustive oracles. `example.json` contains a nine-cycle, with zero-based vertex labels, an undirected edge list, terminals and the excess parameter.
- The transcript files and `example_result.json` give the expected outputs. `sources.md` records provenance. `SHA256SUMS` covers the distribution before rebuilding.

## Running the checks

Use Python 3.10 or later with assertions enabled. No third-party Python packages are required. From the extracted folder, run `make check` or the following commands.

```sh
python3 -B verify.py
python3 -B hierarchy.py
python3 -B table_example.py
python3 -B detour.py example.json
```

To use a different detour example, supply JSON with the same fields. The terminals must be distinct, the graph simple, the vertices numbered 0 through n-1, and k positive. The program returns a path if present and names the branch that found it. It enumerates simple paths, so use only small instances.

## Rebuilding

Use `make paper` or run `pdflatex -interaction=nonstopmode -halt-on-error long_paths.tex` three times. The paper uses standard TeX Live packages including Latin Modern, AMS, mathtools, microtype, booktabs, tabularx, enumitem, fancyhdr, titlesec, TikZ and hyperref. PDF metadata and document IDs may vary with the build. Run `sha256sum -c SHA256SUMS` before rebuilding to verify the original distribution.

## Verification scope

These are reproducible finite tests of the reductions. The scripts use explicit lists, tiny fields and exhaustive search. They omit the fast contraction algorithms, large-scale graph decomposition and full asymptotic solver. No empirical speedup is claimed. The research manuscript is AI-generated, unrefereed and has no formal verification of its new results.
