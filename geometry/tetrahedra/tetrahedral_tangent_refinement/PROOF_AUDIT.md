# Proof audit and release scope

## Result

The final paper establishes the computer-assisted universal enclosure bound

    9/2 <= v_* <= 9(100000/162511)^(1/3)
                     = 7.655053939568934627783762403456... .

The upper endpoint is below the stronger supplied endpoint `450^(1/3)` by approximately `0.0080403843665964`. The interval width above 4.5 decreases by approximately `0.2541936327%`.

The result is not a determination of the exact extremal constant. The lower endpoint remains 4.5. The review and execution checks described here are internal mathematical and computational audits; no external peer review or proof-assistant formalization is claimed.

## Proof dependencies

1. The paper reproduces and attributes the minimum-enclosure position, mixed-area competitors, corner inequality, complementary-excursion constraints, elementary contact caps, and pair-defect volume bound from the supplied research and standard mixed-volume theory.
2. A new use of the product-support tangent plane gives the unconditional depth improvement `q = (2/25)e^2`, followed by the explicit strengthened polynomial threshold. A conditional variant gives `q = (31/200)e^2` for `e <= 7/100` and target at most `813/500`.
3. A fresh exact forest proves the finite contact alternative at `theta0 = 13/8`, `D0 = 16934/8192`, `R0 = 3528/1000`, with endpoint scale `Q = 2^22` and nine rational excursion rectangles per complementary matching.
4. The sharp complementary-excursion sum bound gives the reflected mixed-volume budget `4 sqrt(theta) - 3`. Centroid interpolation then transfers the new finite alternative to `theta = 162511/100000`. This last step is an analytic deduction with exact rational constant comparisons, not another exhaustive traversal.

The separate appendix at threshold `8101/5000` illustrates a transfer of the inherited retained-depth certificate. It is not required for the fresh base forest, and its inherited logs are explicitly identified as records supplied with the attachment.

## Complete new finite execution

All 729 cap arrays, numbered 0 through 728, passed. No unresolved node was accepted.

| Counter | Total |
|---|---:|
| Root cap arrays | 729 |
| Visited nodes | 21,884,634 |
| Accepted leaves | 12,280,565 |
| Depth-contraction rejection leaves | 20,425 |
| Binary splits | 6,867,027 |
| Three-way chamber splits | 2,716,617 |
| Accepted leaves selecting a certificate with mu > 0 | 5,819,295 |
| Maximum subdivision depth | 30 |
| Unresolved cases | 0 |

Accepted leaves include empty outer row polygons as well as surviving polynomial certificates. Depth-contraction rejections have their own counter. The retained defect multiplier is nonnegative; a positive multiplier does not assert that every individual raw defect is positive.

Both the per-case and global identities hold:

    nodes = accepted + depth_rejected + binary + ternary
    nodes = roots + 2*binary + 3*ternary.

These identities check execution accounting. Domain coverage itself follows from the mathematical rectangle cover, closed interval bisections, and the three minimum-coordinate chambers, with ties covered in every applicable branch.

## Sources, execution record, and replay

The original executed source is `code/verify_fine_fast.cpp`, called with arguments

    begin end 13 8 16934 8192.

Its SHA-256 is

    70f6b4f4c653c81531a76d3bfc44e8c6a4c865b8b01cbc1d6f4018a8109006c5.

The release source is `code/verify_main_13_8.cpp`, which freezes these exact constants and accepts only `begin end`. Its SHA-256 is

    41c507db84e9b7ee3790174e9538952c39e386ed9a3a4a84cc138ac2b70316c8.

The proof engine and data layout are byte identical. The original source, release source, their diff, and the exact equivalence receipt are included. A completed frozen-source replay of cap case zero reproduces all original counts, including 23,647 visited nodes.

Every successful cap log is under `verification/main_cases/`. The logs document complete traversals and counts; they are not a serialized list of every leaf box and polynomial. Deterministic replay regenerates those local certificates. See the README for compilation, parallel replay, and complete record-audit commands.

## Independent checks and their limits

The primary and independently written record checkers were both executed after all 729 runs completed. They agree on all counters and check the exact parameters, all cap arrays, case coverage, source identities, and the representative frozen-source replay. Their JSON outputs are included.

The analytic inequalities, geometric normalization, signed polynomial scaling, fixed-candidate quantifier order, row-vertex construction, and the final transfer received separate internal reviews. A single candidate must survive every row-vertex tuple within a node; choosing a different candidate at each tuple would not justify the theorem and is not what the program does.

The complete primary forest uses signed 128-bit polynomial arithmetic. The audit bounds every relevant intermediate expression, including the inexpensive affine shortcut, by a conservative quantity below `2^123`, hence below the signed 128-bit limit. Endpoint and row-vertex operations fit signed 64-bit integers. No floating-point number controls proof acceptance.

A separate implementation at `Q = 2^20` completed cap case zero in 23,881 nodes. A further sample contains 288 exact evaluations over eight fixed cells: 222 passing and 66 failing comparisons. That evaluator's native and arbitrary-precision GMP traces are byte identical, and an independent Python Fraction calculation reconstructs the same affine minima by enumerating depth-slice vertices. This is a bounded cross-check of the formulas and arithmetic; it is not a second complete replay of the main forest or a byte-identical replay of the main source.

## Supporting records

- `verification/main_certificate_checked.json`: complete primary record and source-equivalence audit.
- `verification/fine_forest_independent_checked.json`: separately implemented complete record audit.
- `verification/PROOF_AUDIT_MAIN.md`: independent finite-source and execution review.
- `verification/ARITHMETIC_AUDIT.md`: explicit intermediate integer bounds.
- `verification/INDEPENDENT_GEOMETRIC_AUDIT.md`: retained-depth foundations and the earlier analytic improvements.
- `verification/final_transfer_audit.md` and `verification/final_transfer_checked.json`: the final endpoint's geometric and exact scalar checks.
- `verification/native_big_subset_checked.json`, `trace_native.jsonl`, and `trace_gmp.jsonl`: bounded independent arithmetic evidence.
- `verification/input_source_hashes.json`: provenance of the two supplied archives and principal source files.

The package excludes unsuccessful and unfinished exploratory runs. The complete fresh 729-case forest and the proved final analytic transfer are the premises supporting the published endpoint in this report.
