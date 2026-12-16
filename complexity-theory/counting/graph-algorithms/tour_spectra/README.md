# Listing the distinct costs of Hamiltonian tours

The manuscript gives an output-sensitive algorithm on arbitrary directed graphs. The time bound is 2^{O(n log log n / sqrt(log n))} times a polynomial in the binary input length and the number of distinct tour costs. See Theorems 1.1 and 1.2 for the guarantees and Sections 2 and 8 for the two external computational inputs.

## Files

- `tour_spectra.pdf` is the typeset paper. All figures and references are in `tour_spectra.tex`.
- `tour_lab.py` contains small models of the representative families, host construction, signed network, arithmetic in the extension ring and prime certificate.
- `solve.py` is a demonstration that returns a witness for each total. Use very small inputs.
- `tiny.json` and `tiny_result.json` are a sample matrix and expected output.
- `verify.py`, `example.py` and `path_check.py` generate the included transcripts. No external dependencies are needed beyond Python 3.10 or later.
- `sources.md` gives repository revisions and the scope of the external assumptions.
- `SHA256SUMS` records the packaged files before rebuilding.

## Running the finite checks

From the extracted directory, run the following commands without Python optimization flags.

```sh
python3 verify.py
python3 example.py
python3 path_check.py
python3 solve.py tiny.json --transform --check
```

Compare the results with `checks.txt`, `example.txt`, `path_checks.txt` and `tiny_result.json`. Alternatively run `make check` on a system with Python 3, Make and diff. To rebuild the PDF, run `make paper` or run pdfLaTeX three times on `tour_spectra.tex` with a standard TeX Live installation that includes the recommended fonts, PGF/TikZ and the LaTeX extra packages. PDF bytes may differ across installations.

## Scope of the code

All implementations here prioritize checks on small graphs. They do not implement either fast tensor contraction theorem. They are not benchmarks of the paper's complexity claims. The code stores intermediate sets, uses the measured family size to choose the frequency threshold, and omits invalid cell choices that have contribution zero. The signed expansion sums over valid cell lists, which is equivalent to joining the two equal codes of each cell. The tests also check unranking separately. The small solver caches results across prime trials.

An input matrix is square and indexed from zero. Use signed integers for costs and JSON null for absent arcs and every diagonal entry. The default demonstration enumerates the tours in each sparse graph. Option `--transform` uses the signed expansion and inverse transform instead, with exhaustive contractions. Option `--check` verifies the answer against direct search on the original graph. Use `--piece-size R` to change the size of the restrictions. For very large costs even the trial prime loop can be expensive.

The paper is an AI-generated research manuscript. The proofs have not been refereed or formalized. No Lean verification of the new results is claimed.
