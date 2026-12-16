#!/bin/sh
# Full repeat with finer arithmetic, a different parallel partition and
# a different optimization level. Does not modify the reference files.
set -eu
cd "$(dirname "$0")"
d=$(mktemp -d)
trap 'rm -f "$d/check" "$d/verify.cpp"; rmdir "$d"' EXIT
sed -e 's/constexpr int K = 32;/constexpr int K = 36;/' \
    -e 's/constexpr int cut = 31;/constexpr int cut = 32;/' \
    -e 's/2\^32/2^36/g' verify.cpp > "$d/verify.cpp"
grep -q 'constexpr int K = 36;' "$d/verify.cpp"
grep -q 'constexpr int cut = 32;' "$d/verify.cpp"
g++ -std=c++17 -O2 -I. -fopenmp -fsanitize=undefined,float-cast-overflow \
    -fno-sanitize-recover=all -ffp-contract=off "$d/verify.cpp" -o "$d/check"
OMP_NUM_THREADS=${1:-8} "$d/check"
