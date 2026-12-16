# Supporting verification summary

All exact finite checks passed. These checks support specific identities and implementations; they do not prove the asymptotic theorem or verify the external partition-rank theorem.

- 780 truncated Gaussian-binomial inversion identities (q=2,3,4,5; b≤12; L≤14).
- 1,839 uniform rectangular matrices over F2, F3, F4 exhaustively enumerated; nullity laws match the exact finite formula.
- 90 comparisons of reduced homogeneous monomial bases with the exact dimension formula; ten exhaustive evaluation matrices have the predicted rank.
- 2,260 trace-polarization coefficient-recovery identities over F2, F3, F4, including degrees divisible by the characteristic and GF4 extension-field trace.
- Three exact dynamic programs calculate the complete kernel-subspace distribution, including its position, not only nullity. Small-m total variation from iid is large and reported exactly.

## Binary cubic illustration

Coefficient space: V_{m,3,2}, the span of nonempty squarefree monomials of degrees 1, 2, 3. Its dimension is Σ_{j=1}^3 binom(m,j). It excludes the constant, so the zero point gives a zero row.

At offset u=0, the limiting full-rank probability is product_{r≥1}(1−2^(−r))≈0.2887880951. Independent point samples can have repeated rows. Even distinct-point samples at modest m need not be close to this limit.

| m | D | trials/model | independent-point full rank | distinct nonzero full rank | iid matrix full rank | expected duplicate pairs |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 92 | 160 | 0/160 | 38/160 | 49/160 | 16.3516 |
| 12 | 298 | 160 | 0/160 | 42/160 | 50/160 | 10.804 |
| 16 | 696 | 160 | 2/160 | 35/160 | 39/160 | 3.69049 |
| 24 | 2324 | 40 | 9/40 | not run | 9/40 | 0.160892 |
| 28 | 3682 | 40 | 12/40 | not run | 9/40 | 0.0252453 |

The larger m=24 and m=28 experiments use only 40 trials per model. For m=28 the independent-point estimate is 12/40=0.30, with Wilson 95% interval approximately [0.181,0.454]. This is a noisy illustration, not quantitative evidence for an error rate or a substitute for the proof. Full nullity counts, both offsets u=0 and u=2 at smaller m, all intervals, seeds, and collision quantities are in results.json.

The default run took about 67 seconds in this environment. Run `python3 verify.py --quick --output exact_results.json` for only the exact finite checks; run without `--quick` to reproduce all experiments. Python standard library only.
