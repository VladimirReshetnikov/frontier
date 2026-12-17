#!/usr/bin/env bash
# Deterministic exact-arithmetic verification runner for all theorems in
# tetrahedral_john_duality.tex. Compiles all C++17 programs with assertions
# enabled (no -DNDEBUG) and signed-integer-overflow sanitizers active.
set -euo pipefail
cd "$(dirname "$0")"
THREADS="${1:-2}"
BUILD_DIR="./.build_checks"
mkdir -p "$BUILD_DIR"
trap 'rm -rf "$BUILD_DIR"' EXIT

CXXFLAGS_STRICT=(-O3 -std=c++17 -fsanitize=signed-integer-overflow,undefined -fno-sanitize-recover=all)
CXXFLAGS_OMP=(-O3 -std=c++17 -fopenmp -fsanitize=signed-integer-overflow,shift -fno-sanitize-recover=all)

echo "=== [1/7] Exact Rational Scalar & Threshold Audit (constants_check.py) ==="
python3 constants_check.py

echo "=== [2/7] Exact Rational Section-John Duality & Deformed 3-Cycle Audit (john_cycle_check.py) ==="
python3 john_cycle_check.py

echo "=== [3/7] Exact Rational Equal-Opposite & Multiplier-Cap Replay (skew.py) ==="
python3 skew.py

echo "=== [4/7] Pure-Integer Exterior Reserve Certificate Gamma=231 (exterior_231.cpp) ==="
g++ "${CXXFLAGS_STRICT[@]}" exterior_231.cpp -o "$BUILD_DIR/exterior_231"
"$BUILD_DIR/exterior_231"

echo "=== [5/7] Pure-Integer 140*delta Partition Minor-Cancellation Certificate (partitions_140.cpp) ==="
g++ "${CXXFLAGS_STRICT[@]}" partitions_140.cpp -o "$BUILD_DIR/partitions_140"
"$BUILD_DIR/partitions_140"

echo "=== [6/7] Asymmetric 4-State Large-A Sub-5 Certificate A >= 4799/1250 (far_asym.cpp) ==="
g++ "${CXXFLAGS_STRICT[@]}" far_asym.cpp -o "$BUILD_DIR/far_asym"
"$BUILD_DIR/far_asym"

echo "=== [7/7] Division-Free Cofactor John-Contact Neighborhood Certificates (tiers_john.cpp) ==="
g++ "${CXXFLAGS_OMP[@]}" tiers_john.cpp -o "$BUILD_DIR/tiers_john"
echo "--- Unconditional local bounds on N(B) ---"
OMP_NUM_THREADS="$THREADS" "$BUILD_DIR/tiers_john" 1024 534 2
OMP_NUM_THREADS="$THREADS" "$BUILD_DIR/tiers_john" 8192 533 2
OMP_NUM_THREADS="$THREADS" "$BUILD_DIR/tiers_john" 32768 526 3
OMP_NUM_THREADS="$THREADS" "$BUILD_DIR/tiers_john" 49152 520 3
OMP_NUM_THREADS="$THREADS" "$BUILD_DIR/tiers_john" 57344 516 3
echo "--- Widened scale-split sub-5 (H_P >= 5.41, m/|K| <= 2700/541 < 5) tiers ---"
OMP_NUM_THREADS="$THREADS" "$BUILD_DIR/tiers_john" 0 541 4 493 500
OMP_NUM_THREADS="$THREADS" "$BUILD_DIR/tiers_john" 1024 541 4 493 500
OMP_NUM_THREADS="$THREADS" "$BUILD_DIR/tiers_john" 8192 541 4 197 200
OMP_NUM_THREADS="$THREADS" "$BUILD_DIR/tiers_john" 16384 541 4 97 100
OMP_NUM_THREADS="$THREADS" "$BUILD_DIR/tiers_john" 32768 541 4 19 20
OMP_NUM_THREADS="$THREADS" "$BUILD_DIR/tiers_john" 49152 541 4 47 50
OMP_NUM_THREADS="$THREADS" "$BUILD_DIR/tiers_john" 65536 541 3 23 25

echo "ALL VERIFICATION CHECKS PASSED."
