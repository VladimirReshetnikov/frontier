#!/bin/sh
set -eu
# First argument is the thread count. An optional second argument names
# a fresh file in which to record sample certificates.
if [ "$#" -gt 2 ]; then exit 2; fi
g++ -O3 -std=c++17 -fopenmp -fsanitize=undefined,float-cast-overflow \
    -fno-sanitize-recover=all -ffp-contract=off verify.cpp -o verify
export OMP_NUM_THREADS=${1:-8}
if [ "$#" -ge 2 ]; then
    if [ -e "$2" ]; then echo "Sample output already exists" >&2; exit 2; fi
    ./verify "$2"
else
    ./verify
fi
