#!/bin/sh
set -eu
cd "$(dirname "$0")"
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
g++ -DTRACE -std=c++17 -O3 -fsanitize=signed-integer-overflow,shift,float-cast-overflow \
  -fno-sanitize-recover=all -ffp-contract=off sections.cpp -o "$d/sections"
"$d/sections" 2>"$d/tree" || { tail "$d/tree"; exit 1; }
python3 audit.py "$d/tree"
