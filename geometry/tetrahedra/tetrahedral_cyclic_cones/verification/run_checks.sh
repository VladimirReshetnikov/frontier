#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p .bins
trap 'rm -rf .bins' EXIT

echo "=== [1/6] Exact rational audit (Theorem 5.3 & near-equal stability Theorem 7.1) ==="
python3 constants_check.py

echo "=== [2/6] Exact integer cubic partition certificate (104*delta bound, Lemma 5.2) ==="
g++ -O3 -std=c++17 -fsanitize=signed-integer-overflow,undefined -fno-sanitize-recover=all partitions_104.cpp -o .bins/partitions_104
.bins/partitions_104

echo "=== [3/6] Balanced Edge-Cone Hierarchy, Triangle Area Correction & 3D Conical Lift ==="
python3 cyclic_cones_check.py

echo "=== [4/6] Exact 4-state asymmetric-rate large-A sub-5 certificate (Theorem 6.2) ==="
g++ -O3 -std=c++17 -fsanitize=signed-integer-overflow,undefined -fno-sanitize-recover=all far_4state.cpp -o .bins/far_4state
.bins/far_4state

echo "=== [5/6] Exact rational equal-opposite certificate (Theorem 7.1) ==="
python3 skew.py

echo "=== [6/6] Scale-split sub-5 neighborhood certificates around M = I (Theorem 8.2) ==="
g++ -O3 -std=c++17 -fsanitize=signed-integer-overflow,undefined -fno-sanitize-recover=all tiers_cap.cpp -o .bins/tiers_cap
.bins/tiers_cap 0 541 197 200
.bins/tiers_cap 1024 541 197 200
.bins/tiers_cap 8192 541 49 50
.bins/tiers_cap 16384 541 19 20
.bins/tiers_cap 32768 541 23 25
.bins/tiers_cap 49152 541 23 25

echo "ALL VERIFICATION CHECKS PASSED."
