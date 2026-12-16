# Independent selected-case cross-check

## Scope

This directory records a cross-check of **case 124 only**, with both native
signed-128 and GMP arbitrary-precision polynomial arithmetic. It is not a
second exhaustive traversal. The full theorem's finite premise comes from
the separate complete primary forest in `../primary/`.

The adapted second source is `../../code/verify_independent.cpp`. It uses
2-dimensional half-plane intersections rather than the primary source's
3-dimensional Cramer construction, lower-endpoint affine allocation rather
than upper-endpoint descent, fixed-point depth contraction, and endpoint
scale 2^19 rather than 2^20.

Its finite engine is inherited unchanged from the support-coupling report's
fast independent verifier. Only its analytic depth-authorization gate was
updated to the new Psi polynomial and its exact parameter ranges. The full
original source is `original_verifier.cpp`; `independent_new.diff` shows the
sole changed block. `INDEPENDENT_AUDIT.md` proves the new gate's integer
range and describes the unchanged engine's arithmetic scope.

Source digests:

- Original: `4077172311cd4370488be86c8b846ad99000bdbdcce850b29ed0f86668699016`
- Adapted: `307c2f9523c6459932a48fb16bb7d920a064aba615faf6db527d9be49585aa73`

## Check the delivered records

From the archive root:

    python3 code/check_independent.py

The checker uses standard-library integers and fractions. It checks the
adapted source identity, exact analytic gate and range bounds, the actual
selected arguments, both zero exit codes, log identities, both tree-count
identities, and equality of all eight counters between the native and GMP
records. Do not run Python with `-O`.

The manifest includes the original absolute build and execution paths as
provenance. They need not exist to use the portable commands below.

## Reproduce the selected runs

From the archive root, with a C++17 compiler supporting signed `__int128_t`:

    mkdir -p build
    g++ -O3 -std=c++17 code/verify_independent.cpp -o build/verify_independent
    build/verify_independent 124 125 327 200 16922 8192 16922

With the GMP C++ development libraries also installed:

    g++ -O3 -std=c++17 -DUSE_GMP code/verify_independent.cpp -lgmpxx -lgmp -o build/verify_independent_gmp
    build/verify_independent_gmp 124 125 327 200 16922 8192 16922

Both runs should end with `PARTIAL INDEPENDENT PASS range=[124,125)`.
Their node, proof, empty, split, chamber, defect and maximum-depth counts
must match the delivered records; their timings may differ.

GMP changes the polynomial arithmetic type. Small row-geometry operations
still use signed 64-bit integers; the arithmetic audit separately bounds
those operations. This scope is stated explicitly so arbitrary-precision
polynomial arithmetic is not mistaken for a formal proof of every software
layer.
