#!/bin/sh
# Verifier of the report "Signed projections and the volume of enclosing tetrahedra" [SP] with the target changed
# from 24/5 to 961/200 = 4.805 (see PATCH.txt; direct.hpp is unchanged).  Same compiler flags as in [SP].
set -eu
cd "$(dirname "$0")"
g++ -std=c++17 -O3 -march=native -fopenmp \
    -fsanitize=signed-integer-overflow,shift,float-cast-overflow \
    -fno-sanitize-recover=all -ffp-contract=off \
    -DRNUM=480500 -DRLABEL='"961/200"' verify.cpp -o verify_bin
OMP_NUM_THREADS=${1:-2} ./verify_bin
rm -f verify_bin
