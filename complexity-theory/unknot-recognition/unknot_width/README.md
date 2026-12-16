# Short products and unknot recognition

The manuscript gives an exact algorithm on inputs with a successful product plan under the stated resource bounds. The universal quasipolynomial bound is conditional. The bounded implementation returns INCONCLUSIVE when it has not proved an answer. That outcome conveys no knot type.

## Reading and rebuilding

Read unknot_width.pdf or build from unknot_width.tex with a current TeX Live distribution and the packages in the preamble, including Latin Modern, TikZ and microtype.

```sh
sh build.sh
```

The manuscript is self-contained as a LaTeX project. The bibliography and vector figures are inline. Rebuilding changes PDF metadata and therefore its checksum.

## Bounded recognition

Use Python 3.10 or newer, with no third-party modules. Tests were run under Python 3.12. Run commands from the directory containing this file.

```sh
python code/recognize.py examples/conway.json
python code/recognize.py examples/hard_unknot_8.json
python code/recognize.py hard_pd.json --case Haken --sparse
python code/recognize.py hard_pd.json --case D43 --sparse
python code/recognize.py hard_pd.json --case "Ochiai II" --sparse
python code/width.py examples/torus_3_5.json -w 2 -k 3 --formula example.smt2
```

The default combines integer linear algebra, width-two saturation, small generating sets, a finite-action test and a short list of projective matrix groups. The sparse option selects the positive tests from Section 10 instead. The input conventions and validity checks are in code/vendor/diagram.py. Each PD entry has cyclic ports with under on ports 0 and 2. Numeric overarc lists are internal data, never accepted as validated diagrams by the CLI.

The width parameter grows the dictionary exponentially. The nominal limit is on word count alone and is not a memory bound. Start at width 2. The full table is unsuitable for large widths. The seed search in this implementation uses original meridians. The general word-seed enumeration and existential real algorithm are specified in the paper. The exporter writes SMT-LIB in QF_NRA when it finds an appropriate plan. SAT would imply knottedness and UNSAT would imply the unknot. No SMT answer is used for the reported verdicts. The code does not implement the general real decision engine or a hierarchy solver.

## Reproducing the data

```sh
python code/check.py
python code/study.py
python code/benchmark.py
```

The first command checks the original ten cases, independently replays the four finite matrix certificates, redoes the 1,000 generated cases and verifies three completed right actions. The second recreates the core study data, formulas, and signed-braid trials. The last command checks each of the 21 converted hard diagrams, recomputes the sparse tests and rewrites results/benchmark.json. The two generating commands overwrite their own result files. The random stream is fixed, with literal braid words stored to allow replay across versions. Run with assertions enabled.

- results/corpus.json records decisions for the supplied ten diagrams.
- results/*_action.json contains the four independent projective matrix witnesses. Equality in the target group is taken modulo sign.
- results/*.smt2 contains generated formulas. They are optional artifacts.
- results/generated.json and results/summary.json describe the randomized braid trials.
- hard_pd.json and results/benchmark.json contain the converted published inputs and the sparse search results. Each triple records the remaining number of letter classes, the number of live positions, and the number of pending requests. A ladder pair records remaining letter classes and scan count.
- sources.json and code/vendor/PROVENANCE.json identify the sources. The vendored files retain their MIT-0 license. The first ten diagrams derive from the supplied December archive. The additional 21 are transformed numerical data from Appendix A of Burton et al., arXiv 2104.14076v1.

SHA256SUMS covers the distributed files except itself. Run `sha256sum -c SHA256SUMS` before rebuilding or regenerating data.
