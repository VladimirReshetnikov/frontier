# Exact arithmetic checks

Run from any working directory:

    python3 verify_exact.py

The default output is `../evidence/exact_validation.json` relative to this script. A different output path can be selected with `--output PATH`.

Only the Python standard library is required. The finite fields are implemented directly, including GF(4) = GF(2)[x]/(x²+x+1). Field identities are checked exhaustively before the mathematical checks.

The program verifies:

1. The complete distribution of `u^T H v` for every alternating matrix H in the cases (q,n) = (2,4), (3,3), (4,3), by enumerating every vector pair.
2. The exact rank counts of all alternating 4 by 4 matrices over GF(2), GF(3), and GF(4); each admissible rank also receives an exhaustive vector-pair check for a canonical representative.
3. The square-root likelihood autocorrelation and its Gram representation, its mean, the rank-sensitive Bhattacharyya identity, and the resulting two-observation likelihood-comparison bound.
4. Likelihood-volume counting and the exact change-of-measure identity used in the third-order proof.
5. Exact maximum-likelihood success probabilities for every three-observation design when n=2, with finite achievability and converse checks.

For the likelihood checks, the square roots of all noise masses are rational, so every calculation uses exact fractions. Both full-support laws and laws with zero masses are tested. The latter check the boundary case that the proof handles by restricting likelihood ratios to the support of the true noise.

The reported results are finite arithmetic verification, not a Lean proof or an independent verification of every analytic step. The asymptotic claims are proved in the accompanying paper; finite enumeration cannot replace those arguments. Some tiny-instance bounds are loose and are recorded as checks of validity, not performance predictions.

The JSON output records the exact source-form counts, probabilities, bounds, and enumeration sizes. Its runtime field may differ across machines; all mathematical values are deterministic.


## Finite numerical bounds for symmetric noise

Run:

    python3 finite_bounds.py

This writes `../evidence/finite_bounds.json` and `../evidence/finite_bounds.csv`. The default channel is binary symmetric noise with flip probability 0.1, and the default matrix sizes are 16, 32, 64, and 128.

These are floating-point evaluations of exact finite formulas. They are neither simulations nor formally certified numerical intervals. The script records its probability-normalization discrepancy and labels the rounding status in the JSON output.

For q-ary symmetric noise, if the actual noise has Hamming weight k, the number of competing noise strings with at least its likelihood is exactly

    V_q(N,k) = sum_{j=0}^k binom(N,j) (q-1)^j.

For a rank cutoff R, the ensemble error is at most

    low(R) + E_{K~Bin(N,p)} min(1, q^(D-N) a(N,R) V_q(N,K)),

where

    a(N,R) = (1+(q-1)q^(-R))^N,
    low(R) = sum_{0<r<R, r even} A(n,r) rho_r^N,

and A(n,r) is the exact alternating-rank count. The implementation scans admissible even cutoffs and keeps the smallest upper error bound. It uses the exact rank-dependent rho_r rather than replacing it by rho_2.

The converse chooses the q^(N-D) most likely noise strings, allowing a fractional final Hamming shell. It follows from the elementary counting fact that at most q^N message/noise pairs can decode correctly, while each noise probability appears in q^D message copies. Thus this upper success bound applies to every fixed-length sensing code, including adaptive ones, independently of the random pairing design.

The plotted Gaussian coordinate includes the third-order correction:

    (N*C - D + 0.5*log_q(N)) / sqrt(N*V).

The exact finite bounds can be wider or shifted at small dimensions; the program does not use the Gaussian approximation to produce either bound.


## Exact 90-percent endpoint certificates

Run:

    python3 certify_endpoints.py

This writes `../evidence/endpoints_exact.json`. For binary noise with flip probability 1/10, it certifies:

| Matrix size n | Any fixed-length strategy needs at least | Some deterministic bilinear design suffices with |
|---|---:|---:|
| 50 | 2406 observations | 2411 observations |
| 100 | 9532 observations | 9536 observations |

The necessity statements concern average success under the uniform prior and therefore also exclude a uniform-in-message success guarantee. The sufficiency statements concern a design whose maximum-likelihood success exceeds 90 percent for every message. The script proves existence from the ensemble bound; it does not list a specific winning design.

This program uses **exact integers throughout**. It takes beta=4/5, evaluates every low-rank contribution and the high-rank likelihood-volume sum over a common integer denominator, and uses the exact high-rank competitor count. The packing converse is also evaluated as an exact rational. The decisive comparisons with 1/10 or 9/10 are integer cross multiplications.

Twelve-place decimal intervals are rounded outward by integer division. Large numerators, denominators, and positive cross-multiplication margins are recorded by their bit lengths, byte lengths, and SHA-256 hashes of minimal-length unsigned big-endian bytes. The program regenerates those integers exactly. These endpoint certificates are separate from the floating-point illustrations produced by `finite_bounds.py`.



