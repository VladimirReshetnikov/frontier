#!/bin/sh
set -eu
cd "$(dirname "$0")/../inherited"
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
# Extract only the first pass, keeping the algorithm and all assertions.
sed '/^  run(Rtarget);$/d' verify.cpp > "$d/first.cpp"
g++ -I. -std=c++17 -O2 -march=native -fopenmp -fsanitize=signed-integer-overflow,shift,float-cast-overflow -fno-sanitize-recover=all -ffp-contract=off "$d/first.cpp" -o "$d/first"
OMP_NUM_THREADS=${1:-7} "$d/first"
