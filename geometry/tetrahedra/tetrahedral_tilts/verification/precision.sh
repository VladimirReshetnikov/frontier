#!/bin/sh
# Repeat the full check on a finer binary grid with a different traversal order.
set -eu
d=$(mktemp -d)
trap 'rm -f "$d/fine.cpp" "$d/fine"; rmdir "$d"' EXIT
sed -e 's/constexpr int K = 32;/constexpr int K = 36;/' \
    -e 's/constexpr int cut = 31;/constexpr int cut = 32;/' \
    -e 's/2\^32/2^36/g' verify.cpp > "$d/fine.cpp"
grep -q 'constexpr int K = 36;' "$d/fine.cpp"
grep -q 'constexpr int cut = 32;' "$d/fine.cpp"
g++ -O2 -std=c++17 -fopenmp -fsanitize=undefined,float-cast-overflow \
    -fno-sanitize-recover=all -ffp-contract=off "$d/fine.cpp" -o "$d/fine"
OMP_NUM_THREADS=${1:-8} "$d/fine"
