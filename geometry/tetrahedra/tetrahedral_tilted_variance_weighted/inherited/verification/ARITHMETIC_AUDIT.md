# Arithmetic audit for the new finite threshold 327/200

## Scope

This audit is for the unchanged inherited primary source
`code/verify_contacts.cpp`, SHA-256
`2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b`,
compiled with `g++ -O3 -std=c++17` and assertions enabled. Every new proof
execution uses parameters

```
FIRST LAST 327 200 16922 8192 16922
```

The new support-depth specialization uses the capped-contact slack coefficient
2/11 proved in the supplied compatibility report, combined with the
common-shift depth-gap argument in the supplied coupling report. This document
checks integer arithmetic; the paper supplies those analytic proofs.

`code/audit_constants.py` independently reconstructs the constants, the
five-rectangle excursion cover, all possible row-vertex determinant values,
the analytic specialization and every numerical envelope below using Python
integers and exact `Fraction` arithmetic. Its output is
`verification/constants.json`. It does not replace the exhaustive verifier.

## Exact constants

| Quantity | Value |
|---|---:|
| Q | 1,048,576 |
| S | 6,291,456 |
| theta | 327/200 |
| retained depth D | 16922/8192 = 8461/4096 |
| DQ | 2,166,016 |
| gap e | 269/4096 |
| diagonal d | 5987671/92274688 |
| RN / RD | 35343/10000 |
| rounded budget Rhat | 3705983/1048576 |
| defect numerator CN over 10^6 | 468627 |
| gnum | 223129 |
| gden | 105400 |
| largest excursion cap numerator over 10^6 | 635000 |

The support-gap threshold is

```
2A = 1927104701968917994688783 / 1178525585381155833643008
   = 1.6351827451804184228...
```

and exceeds 327/200. The verifier's corner threshold is

```
Rhat^3/27 = 50899119362977097087 / 31128880624384868352
          = 1.6351092086204080943...
```

The raw defect budget is 1199683/2560000 = 0.468626171875, strictly below
the outward rounded threshold 468627/1000000. These rounding directions
make the finite assertion stronger than required for the geometric reduction.

## Principal signed-128 bound

All successful depth contractions have 0 <= lo_i <= hi_i <= DQ,
D < 2.1, and slack = sum hi_i - DQ < 6.3Q. Every accepted row vertex is
nonnegative with sum (1+D)S < 3.1S. Each row occurs in at most one selected
reciprocal edge. There are at most two such edges. The unchanged candidate
family has 0 <= k_i <= 3 and 0 <= mu <= 16.

Since GN=DN, both the uniform budget and the first face endpoint equal the
same rounded value; the returned budget is Rhat*Q < 4Q. A directed corner
cycle sum is below 2(3.1)^3 S^3. Hence the difference between 27 times a
cycle sum and a target cube has absolute value below 1700 S^3.

The absolute sum of all initial corner terms is at most
42840*10^6*Q*S^3. The cached defect expression is bounded in absolute value
by 47*10^6*Q*S^3, so its largest multiplier contributes at most
20304*10^6*Q*S^3. Every affine coefficient has absolute value below
6440*10^6*S^3, and all greedy allocation corrections together, or the
capacity-free shortcut, have absolute value below
40572*10^6*Q*S^3. Consequently every intermediate partial sum is bounded by

```
105000*10^6*Q*S^3
= 27418437588859789682336071680000000000
< 2^125 < 2^127.
```

This uses absolute term bounds and does not rely on cancellation. The same
calculation with one fewer factor of S bounds the pure row-defect stage by
67*10^6*Q*S^2 < 2^92. The direct coupled interval-defect test has at most two
products with endpoint magnitude below 2.1Q, and remains below 2^65 after
scaling by 10^6. All potentially large products in the source are promoted
to signed `__int128_t` at the first large factor.

## Auxiliary expressions and directed division

The two support endpoint argument pairs are (16922,16922) and
(169220000,207609856). For a cap sum bounded by 3*635000 and a depth endpoint
bounded by DQ, the largest common-denominator endpoint numerator is

```
3794941787142113219051520000000000
```

(112 bits), and its denominator is

```
1053952194969600000000000000.
```

Their sum is below 2^115, so the adjustment by denominator minus one in
outward division also fits. The first endpoint has numerator
31836693774924251136000000 and denominator 8590622520000000000. All endpoint
terms are nonnegative for the present parameters, so these bounds cover
partial sums as well.

The scalar checker separately bounds absolute values before cancellation
in the uniform-budget numerator, defect-budget initialization, cap-cover
search, depth-admissibility comparisons and the cubic volume-ceiling search.
Every such bound is below 2^90. The script includes the divisor in the bound
for every outward-division numerator. All divisors are positive. The small
parameter products evaluated before promotion, including GN*10^6,
TD*(Q+DQ), DN*10000, DD*(RN-10000), gnum and gden, are below 2^63.

## Ordinary signed-64 geometry

Row inequality coefficients belong to {-1,0,1}, and each right side has
absolute value below 3.1Q after an infeasible coordinate interval has been
rejected. Each Cramer determinant includes at most one right side per
product. Its expanded absolute bound is therefore 18.6Q. Multiplication by
6/determinant gives a candidate coordinate below 112Q, including rejected
candidates, and each membership dot product is below 336Q < 2^29. The possible
nonzero normal determinants are +/-1, +/-2 and +/-3, all dividing 6.

Depth contraction uses four variables only. During a subsequently rejected
pass, temporary magnitudes can be bounded by 9DQ per coordinate and 30DQ in
sums, still far inside signed 64 bits. Validated depth coordinates used in
polynomial comparisons lie in [0,DQ]. At most 28 active pairs per row give
fewer than 28^4 tuples. The fail-closed node cap is 20,000,000 per process.
Indices, counters and tree accounting are consequently safe.

## Independent native and arbitrary-precision checks

`code/verify_independent.cpp` differs from the inherited independent checker
only in its analytic startup guard: it checks the capped-contact 2/11 depth
lemma instead of the weaker 3/20 lemma, with the corresponding theta cap.
The exact diff is retained. The finite-domain engine, two-dimensional row
vertices, endpoint scale 2^19, candidate family and depth minimization are
unchanged. `code/audit_independent.py` reverses those exact edits and checks
the SHA-256 of the inherited source, thereby checking this limited scope.

The independent native envelope is

```
42372*10^6*200*2^19*(6*2^19)^3
= 138306433037519881954755241574400000000
< 2^127.
```

The new startup denominator 11*8192^2 is smaller than the old audited bound;
its unreduced cross multiplication is independently checked below 2^108.
The GMP build evaluates the same polynomial expressions with arbitrary
precision. Ordinary row geometry remains bounded by the signed-64 estimates.
The selected native/GMP cases and their agreement are reported separately;
they are cross-checks rather than a second complete forest.
