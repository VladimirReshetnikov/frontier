#!/bin/sh
set -eu
cd "$(dirname "$0")"
d=$(mktemp -d)
trap 'rm -f "$d/symmetric"; rmdir "$d"' EXIT
bits=
if [ "${SECOND_GRID:-0}" = 1 ]; then bits=-DSECOND_GRID; fi
g++ $bits -std=c++17 -O3 -march=native -fsanitize=signed-integer-overflow,shift,float-cast-overflow \
  -fno-sanitize-recover=all -ffp-contract=off symmetric.cpp -o "$d/symmetric"
"$d/symmetric"
sh run.sh "${1:-8}"
python3 examples.py
