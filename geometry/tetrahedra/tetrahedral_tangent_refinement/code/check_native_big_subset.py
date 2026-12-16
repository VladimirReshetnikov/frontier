#!/usr/bin/env python3
"""Compare bounded native/GMP traces and rederive each affine polynomial
using independent exact Fraction arithmetic. No geometric claim is proved
by this sample; complete-forest verification remains separate.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json

root = Path(__file__).resolve().parents[1] / "verification"
native = (root / "trace_native.jsonl").read_bytes()
big = (root / "trace_gmp.jsonl").read_bytes()
assert native == big
records = [json.loads(line) for line in native.splitlines()]
assert len(records) >= 100
positive = negative = 0
theta = F(13, 8)
R = F(3528, 1000)
D = F(16934, 8192)
for record in records:
    Q, S = record["Q"], record["S"]
    assert S == 6*Q and F(record["DQ"], Q) == D
    Y = [[F(y, S) for y in row] for row in record["rows"]]
    assert all(sum(row) == 1+D for row in Y)
    assert all(y >= 0 for row in Y for y in row)
    cycles = []
    for omitted in range(4):
        i, j, k = [x for x in range(4) if x != omitted]
        cycles.append(Y[i][j]*Y[j][k]*Y[k][i]+Y[i][k]*Y[k][j]*Y[j][i])
    edges = [(i, j) for i in range(4) for j in range(i+1, 4)
             if record["least"][i] == j and record["least"][j] == i]
    mu, weight = record["mu"], record["weight"]
    # Direct symbolic expansion of Phi(a,Y), independently of integer scaling.
    C = sum(weight[i]*D*(cycles[i]-theta) for i in range(4))
    C += mu*(-sum(Y[i][j]*Y[j][i] for i, j in edges)-(R-1-D))
    A = [-weight[i]*(cycles[i]-theta) for i in range(4)]
    for i, j in edges:
        A[i] += mu*Y[i][j]
        A[j] += mu*Y[j][i]
    common = 8*1000*Q*S**3
    assert C*common == int(record["constant"])
    assert [a*common/Q for a in A] == list(map(int, record["coefficients"]))

    # The exact minimum over the four-dimensional box intersected with its
    # depth-sum plane is attained at a vertex with three coordinates at bounds.
    # Enumerate those vertices, independently of the verifier's greedy method.
    lo = [F(x, Q) for x in record["lo"]]
    hi = [F(x, Q) for x in record["hi"]]
    values = []
    for free in range(4):
        fixed = [i for i in range(4) if i != free]
        for mask in range(8):
            a = [F(0)]*4
            for bit, index in enumerate(fixed):
                a[index] = hi[index] if mask & (1 << bit) else lo[index]
            a[free] = D-sum(a)
            if lo[free] <= a[free] <= hi[free]:
                values.append(C+sum(A[i]*a[i] for i in range(4)))
    assert values
    passed = min(values) >= 0
    assert passed == record["pass"]
    if passed:
        positive += 1
    else:
        negative += 1

assert positive and negative
print(json.dumps({
    "status": "PASS: native and GMP traces identical; independent rational polynomials and vertex minima agree",
    "scope": "Bounded arithmetic sample, not a complete certificate traversal",
    "records": len(records), "passing_comparisons": positive,
    "failing_comparisons": negative,
    "trace_sha256": hashlib.sha256(native).hexdigest(),
}, indent=2))
