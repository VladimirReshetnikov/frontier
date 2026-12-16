# Proof status and verification boundary

## Main assertion

    9/2 <= v_* <= (7231623046875/16257362402)^(1/3).

All proof computations required by the manuscript have completed successfully.
The target is theta=16257362402/9919921875. The lower endpoint is unchanged.
The exact enclosure constant remains undetermined.

## Analytic proof

- Exhaustive two-case split in the largest original support depth.
- Upper and positive lower contact caps, with fixed-weight normalization.
- Three rational convex-dual certificates retaining the full transformed product.
- Two sharp row-product intervals, with 92 Bernstein coefficient checks.
- Three affine pair-certificate intervals, with 57 coefficient checks.
- Full linear, quadratic, and cubic row-gap expansion.
- All 32 vertex inequalities in two closed four-dimensional boxes.
- Strict original depth bound D_original > 6464/3125.
- Exact reflected transfer, including justified equality in its paired budget.

The primary rational computations and independent implementations all pass.
The independent polynomial checker reconstructs coefficients by rational
interpolation. The independent dual checker solves the multiplier systems by
rational Gaussian elimination and also bounds the logarithm by an exact
rational series. The independent aggregation checker recomputes every vertex.
None of these checks relies on numerical optimization or sampled floating data.

## Complete new finite proof

    theta_0 = 819/500
    D_0     = 8465/4096
    tuple   = 819 500 16930 8192 16930

All 125 root cases completed successfully, with zero unresolved cases.

| Record | Count |
| --- | ---: |
| Visited nodes | 24,204,127 |
| Accepted leaves | 15,762,037 |
| Empty leaves | 4,452 |
| Binary subdivisions | 4,509,637 |
| Three-way subdivisions | 527,276 |
| Four-way subdivisions | 3,400,725 |
| Defect-assisted leaves | 7,873,849 |
| Maximum recursion depth | 43 |

The fresh eight-worker execution took 710.349326133728 seconds.
The unchanged source has SHA-256

    2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b

The independent finite audit checks the cap cover, closed continuous domains,
row-vertex determinant scale, native integer ranges, source identity, exact
parameters, all 125 root indices, successful return codes, all log hashes,
and both tree-accounting identities. The complete logs and execution manifest
are supplied. The arithmetic envelope is below 2^125 for signed 128-bit
principal calculations, with separate bounds for ordinary 64-bit work.

A fresh undefined-behavior-sanitized replay of root 109 passed without
diagnostics and matched every non-timing field of the native record.
This is an extra selected check, not a second full traversal.

## What the verification does and does not mean

The finite argument is a continuous-domain proof: row polygons are outward
relaxations, all branch boundaries are included, and each accepted certificate
holds throughout its closed cell. It is not finite point sampling.

A short audit of recorded PASS lines alone would not prove the terminal
inequalities. The finite theorem relies jointly on the mathematical acceptance
argument, the audited implementation and arithmetic, and its complete successful
execution. Its full replay is supplied for that reason.

This is exact computer-assisted mathematics, not a Lean, Rocq, or other
proof-assistant formalization. There is no second independently implemented
full finite traversal. No optimality or exhaustive worldwide priority claim
is made. The comparison is with the three actual attached final theorems.
