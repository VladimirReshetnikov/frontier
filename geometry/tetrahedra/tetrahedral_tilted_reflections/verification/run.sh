#!/bin/sh
set -eu
THREADS="${1:-2}"
OUT="${2:-}"

CXX="${CXX:-g++}"
CXXFLAGS="-O3 -fopenmp -Wall -Wextra -Werror -fsanitize=undefined -fno-sanitize-recover=all"

cd "$(dirname "$0")"
"$CXX" $CXXFLAGS verify.cpp -o verify
if [ -n "$OUT" ]; then
  OMP_NUM_THREADS="$THREADS" ./verify "$OUT"
  python3 replay.py "$OUT"
else
  OMP_NUM_THREADS="$THREADS" ./verify
  python3 replay.py samples.txt
fi
python3 obstructions.py
rm -f verify
