#!/usr/bin/env bash
# Replays Pass 1 (R0 = 9/2, 65,555 leaves) of inherited/verify.cpp directly.
set -euo pipefail
cd "$(dirname "$0")"
THREADS="${1:-2}"
BUILD_DIR="./.build_first"
mkdir -p "$BUILD_DIR"
trap 'rm -rf "$BUILD_DIR"' EXIT

sed '/^  run(Rtarget);$/d' ../inherited/verify.cpp > "$BUILD_DIR/first.cpp"
cp ../inherited/direct.hpp "$BUILD_DIR/direct.hpp"
g++ -I"$BUILD_DIR" -O2 -std=c++17 -fopenmp \
    -fsanitize=signed-integer-overflow,shift,float-cast-overflow \
    -fno-sanitize-recover=all -ffp-contract=off \
    "$BUILD_DIR/first.cpp" -o "$BUILD_DIR/first"
OMP_NUM_THREADS="$THREADS" "$BUILD_DIR/first"
