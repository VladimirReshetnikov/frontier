#!/bin/sh
set -eu
g++ -O3 -std=c++17 -march=native -mprefer-vector-width=512 -fno-math-errno -ffp-contract=off -fopenmp verify.cpp -o verify
OMP_NUM_THREADS=${1:-8} ./verify "${2:-new_samples.txt}"
