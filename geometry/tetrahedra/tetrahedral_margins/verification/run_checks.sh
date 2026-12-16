#!/bin/sh
set -eu
cd "$(dirname "$0")"
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
build_check() {
    g++ -std=c++17 -O2 -ffp-contract=off -fsanitize=signed-integer-overflow,shift,float-cast-overflow -fno-sanitize-recover=all "$1.cpp" -o "$d/$1"
}
python3 constants.py
build_check partitions
"$d/partitions"
python3 far_check.py
python3 skew.py
build_check tiers
"$d/tiers" 1024 534
"$d/tiers" 8192 533
"$d/tiers" 24576 530
"$d/tiers" 32768 525
"$d/tiers" 49152 516
echo "ALL NEW CHECKS PASSED"
