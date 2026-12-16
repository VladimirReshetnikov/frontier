#!/usr/bin/env python3
"""Independent cubic products and consistency checks across both censuses."""
import csv
import json
from math import gcd, isqrt
from pathlib import Path

root = Path(__file__).resolve().parent
polys = json.loads((root/'class-polynomials.json').read_text())
results = list(map(json.loads,(root/'results.jsonl').read_text().splitlines()))
for record in results[:3]:
    data = record["factor"]
    d,k = str(data['order']),data['D']
    f = [tuple(map(int,c)) for c in data['cubic']]
    g = [tuple(map(int,c)) for c in data['conjugate']]
    assert g == [(a,-b) for a,b in f] and f[-1] == (2,0)
    a,b = [0]*7,[0]*7
    for i,(x,y) in enumerate(f):
        for j,(u,v) in enumerate(g):
            a[i+j] += x*u+k*y*v
            b[i+j] += x*v+y*u
    assert a == [4*int(c) for c in polys[d]] and not any(b)

rows = list(csv.DictReader((root/'coefficient-fields.csv').open()))
expected = {int(x["discriminant"]):x["certificate"] for x in csv.DictReader((root/'rational-orders.csv').open())}
assert len(rows) == len(expected) == 101
fields = set()
for row in rows:
    d,d0,f,r,k = (int(row[x]) for x in
        ('order_discriminant','base_discriminant','conductor','quadratic_radicand','quadratic_discriminant'))
    assert d0*f*f == d and k == r*(1 if r%4 == 1 else 4)
    assert all(r%(p*p) for p in range(2,isqrt(r)+1))
    fields.add(r)
    assert row['minimum_over_quadratic_subfield'] == '4'
    assert row['minimum_over_cubic_subfield'] == '3'
    assert row['rational_minimum'] == ('6_or_7' if expected[d] == 'not resolved by the census' else '7')
    # Reduced forms via b-first enumeration and nonnegative tie conventions.
    forms = []
    lim = isqrt(-d//3)
    for b in range(-lim,lim+1):
        for a in range(max(abs(b),1),lim+1):
            if (b*b-d)%(4*a):
                continue
            c = (b*b-d)//(4*a)
            if c>=a and (b>=0 or (a!=c and a!=-b)) and gcd(gcd(a,b),c)==1:
                forms.append((a,b,c))
    assert len(forms) == 6
assert len(fields) == 48
print('Verified three exact conjugate cubic products.')
print('Verified 101 rows against the earlier census, including 606 reduced forms.')
print('48 different quadratic fields; six unresolved rational rows.')
