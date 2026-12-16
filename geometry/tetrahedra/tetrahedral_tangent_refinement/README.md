# Tangent support and tetrahedral enclosures

This archive contains the paper, its LaTeX source and figures, the exact mathematical verification code, and the completed execution records.

## Main result

For every three-dimensional convex body K,

`m(K) / volume(K) <= 9*(100000/162511)^(1/3) = (72900000/162511)^(1/3)`.

Together with the parallelepiped example, this gives

`4.5 <= v_* <= 7.655053939568934627...`.

The stronger supplied report had upper endpoint `450^(1/3) = 7.663094323935531...`. The decrease is approximately `0.0080403843665964`, or `0.2541936327%` of the previous interval width above 4.5.

The exact finite calculation proves the intermediate threshold `13/8`, with upper endpoint `7.655226665093822965...`. The final analytic transfer, checked with rational arithmetic, improves the threshold to `162511/100000`; it requires no additional forest.

The result is computer assisted. The analytic reductions are proved in the paper. The finite part covers continuous real depth boxes and complete row polygons using exact integer inequalities. This is not a proof-assistant formalization.

## Contents

- `tetrahedral_tangent_refinement.pdf`: complete paper.
- `tetrahedral_tangent_refinement.tex`: complete LaTeX source; the two figure PDFs are in `figures/`.
- `code/`: exact verifier, rational constants and record checkers, independent arithmetic checks, and figure source.
- `verification/`: completed case records, arithmetic and mathematical audits, source hashes, and the independent arithmetic sample.
- `SOURCES.md`: source provenance and public-literature context.
- `SHA256SUMS.txt`: hashes of the distributed files.

The inherited certificate used in the analytic-transfer appendix is explicitly identified. Its old execution records are copied from the supplied report and are not described as newly executed work.

## Compile the paper

From this directory, use either:

```sh
tectonic tetrahedral_tangent_refinement.tex
```

or a standard LaTeX installation:

```sh
pdflatex tetrahedral_tangent_refinement.tex
pdflatex tetrahedral_tangent_refinement.tex
```

The source uses common AMS, Latin Modern, geometry, graphicx, microtype, booktabs, and hyperref packages. The figures are already included, so Python is unnecessary for compiling the PDF.

## Exact scalar and arithmetic checks

The scalar scripts use only Python's standard library and exact `Fraction` arithmetic:

```sh
python3 code/check_strengthened_depth_gap.py
python3 code/check_conditional_depth_gap.py
python3 code/check_certificate_transfer.py
python3 code/check_gamma_independent.py
python3 code/check_final_transfer.py
python3 code/check_native_big_subset.py
```

The last command checks the distributed native/GMP traces from the separate evaluator at Q = 2^20 and independently reconstructs all 288 sampled certificate expressions and their exact depth minima. The complete primary forest uses Q = 2^22. The sample is an implementation cross-check; it does not replace the complete forest.

## Replay the main finite proof

The main verifier requires a C++17 compiler supporting signed 128-bit integers, such as GCC or Clang. Build it with assertions enabled:

```sh
mkdir -p build
g++ -O3 -std=c++17 code/verify_main_13_8.cpp -o build/verify_main_13_8
```

The arguments are the first case and the one-past-last case. All 729 cases are required for the theorem. A sequential full replay is:

```sh
build/verify_main_13_8 0 729 > replay_all.log
```

Each case is a continuous-domain proof, not a sample point. A `PASS` summary means that every node in the requested range was accepted by a valid certificate or proved empty. A depth limit, inability to subdivide, or other unresolved node produces failure.

The archive's completed records are per-case logs, allowing parallel execution and independent coverage checks. Logs record completed traversals and their counts; on replay, the deterministic verifier reconstructs the individual row-polygon certificates.

A parallel full replay, producing one log per cap case, is:

```sh
python3 code/replay_main.py --executable build/verify_main_13_8 --jobs 8 --output replay_logs
```

Choose the job count for the available CPU resources. The output directory must be new; `--resume` explicitly permits reusing completed valid per-case logs. A restricted case range is a diagnostic and does not prove the full theorem.

The distributed original execution used `verify_fine_fast.cpp` with arguments `begin end 13 8 16934 8192`. The release source `verify_main_13_8.cpp` freezes exactly those parameters and keeps the proof engine and data layout byte identical. The source hashes, source diff, equivalence receipt, and a matching representative case-0 replay are included.

## Audit the complete distributed record

The following commands check the exact constants, all 729 case IDs, the complete log format, tree accounting, source identities, and the frozen-source representative replay:

```sh
python3 code/check_main_certificate.py --log-dir verification/main_cases --recorded-source code/verify_fine_fast.cpp --frozen-source code/verify_main_13_8.cpp --equivalence verification/source_equivalence_main.json --representative-log verification/frozen_main_case0.log
python3 code/check_fine_forest_independent.py --log-dir verification/main_cases --source code/verify_fine_fast.cpp --frozen-source code/verify_main_13_8.cpp --representative-log verification/frozen_main_case0.log
```

These two record audits were implemented separately. Their JSON outputs are distributed in `verification/`. Record audits check coverage and consistency; the C++ replay performs the polynomial acceptance calculations themselves.


## Rebuild the bounded native/GMP comparison

GMP is optional and is needed only for this independent arbitrary-precision sample:

```sh
g++ -O2 -std=c++17 code/trace_native_big_subset.cpp -o build/trace_native
g++ -O2 -std=c++17 -DUSE_GMP code/trace_native_big_subset.cpp -lgmpxx -lgmp -o build/trace_gmp
build/trace_native > verification/trace_native.jsonl
build/trace_gmp > verification/trace_gmp.jsonl
python3 code/check_native_big_subset.py
```

These traces include both passing and failing comparisons. Their exact signs agree with an independent Python enumeration of the vertices of each depth slice.

## Optional figure regeneration

`code/make_figure.py` uses NumPy and Matplotlib to regenerate the explanatory depth-gap plot. Plot values do not enter proof acceptance. The contact-chamber diagram is reproduced from the supplied retained-depth report, as identified in the paper and source notes.

## Scope

The exact value of the extremal constant is not determined by this work. The archive proves the stated narrower interval and records additional analytic inequalities that may help further improvements. It makes no worldwide priority claim.
