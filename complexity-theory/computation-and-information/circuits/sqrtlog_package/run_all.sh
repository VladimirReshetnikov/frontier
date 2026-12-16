#!/bin/sh
# Re-runs every verification script and rewrites the logs in verification/.
# Requirements: Python 3.10+, numpy, scipy, sympy.  Total running time: about two minutes
# (most of it in netcoding_gap.py).
set -e
cd "$(dirname "$0")/code"
mkdir -p ../verification
python3 test_intmul.py              | tee ../verification/intmul.txt
python3 test_shifter.py             | tee ../verification/shifter.txt
python3 test_shifter_via_intmul.py  | tee ../verification/shifter_via_intmul.txt
python3 test_normalise.py           | tee ../verification/normalise.txt
python3 netcoding_gap.py            | tee ../verification/netcoding_gap.txt
python3 group_shifters.py           | tee ../verification/group_shifters.txt
python3 formal_lower_bound.py       | tee ../verification/formal_lower_bound.txt
python3 check_inequalities.py       | tee ../verification/inequalities.txt
echo "ALL VERIFICATION SCRIPTS COMPLETED"
