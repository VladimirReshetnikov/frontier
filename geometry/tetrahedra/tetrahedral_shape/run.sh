#!/bin/sh
set -eu
g++ -O3 -std=c++17 -march=native -fno-math-errno -ffp-contract=off -fopenmp verify.cpp -o verify
OMP_NUM_THREADS=${1:-4} ./verify samples.txt
