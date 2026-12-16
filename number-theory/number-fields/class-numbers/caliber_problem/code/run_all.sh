#!/bin/bash
# Full computation for M = 1000:  Tier A (exact, D <= 4e8)  then  Tier B (certificates, 4e8 < D <= 1.5e10).
set -e
cd "$(dirname "$0")"
M=1000; X0=400000000; B=15000000000
python3 make_constants.py $M > ../data/constants_M$M.txt
gcc -O2 -fopenmp -o tierA tierA.c -lm
gcc -O2 -fopenmp -o tierB tierB.c -lm
date > ../data/run_log.txt
( time ./tierA $X0 $M ../data/tierA_kappa_le_$M.txt ) >> ../data/run_log.txt 2>&1
date >> ../data/run_log.txt
( time ./tierB $X0 $B $M ../data/tierB_uncertified.txt 1 ) >> ../data/run_log.txt 2>&1
date >> ../data/run_log.txt
echo DONE >> ../data/run_log.txt
