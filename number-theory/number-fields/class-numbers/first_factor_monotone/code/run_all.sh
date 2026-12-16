#!/bin/sh
# Reruns every computation of the report and stores the outputs in ../logs.
# Requirements: Python 3 with numpy, mpmath, sympy and python-flint; about 1 GB of memory;
# about three minutes on one core.
set -e
cd "$(dirname "$0")"
mkdir -p ../logs ../data
python3 exact_h1.py 3000            | tee ../logs/exact_h1.log
python3 enclosures.py 500 1000000 1000 | tee ../logs/enclosures.log
python3 analytic.py                 | tee ../logs/analytic.log
python3 fft_check.py 30000 99991 100003 200003 300007 499979 500009 750019 999983 1000003 \
                                    | tee ../logs/fft_check.log
python3 spot_check.py 150 1000      | tee ../logs/spot_check.log
python3 tail_test.py 300 6000       | tee ../logs/tail_test.log
python3 test_formula.py             | tee ../logs/test_formula.log
python3 pp_test.py                  | tee ../logs/pp_test.log
echo ALL DONE
