#!/usr/bin/env python3
"""Check the representative-marking bound and its equality cases exactly."""
from math import comb
from pathlib import Path
import json


def main():
    previous = [1]
    comparisons = 0
    for n in range(1, 81):
        row = [0]*(n+1)
        for k in range(1, n+1):
            row[k] = previous[k-1]+(k*previous[k] if k < len(previous) else 0)
            lhs = (n-k+1)*row[k]
            rhs = comb(n, k)*k**(n-k)
            assert lhs <= rhs
            assert (lhs == rhs) == (k == 1 or n-k <= 1)
            comparisons += 1
        previous = row
    result = {"status": "passed", "maximum_n": 80,
              "exact_inequality_and_equality_checks": comparisons}
    Path(__file__).with_name('stirling_bound_check.json').write_text(
        json.dumps(result, indent=2)+'\n')
    print(json.dumps(result))


if __name__ == '__main__':
    main()
