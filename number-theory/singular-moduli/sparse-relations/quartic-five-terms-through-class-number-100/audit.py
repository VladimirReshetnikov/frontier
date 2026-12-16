"""Reconcile every residual chart and independently check the boundary norm."""
from collections import Counter
import json
from pathlib import Path

st = 'smd-relative-quartic-'
base = json.loads(Path(st+'pure-dyadic-baseline.json').read_text())
counts = Counter()
for cur in base:
    h = cur["h"]
    data = [json.loads(row) for row in Path(f'replay-{h}.jsonl').read_text().splitlines()]
    witnesses, summary = data[:-1], data[-1]
    assert summary['orders'] == cur['orders']
    assert len({(r['D'], tuple(r.get('W', ()))) for r in witnesses}) == len(witnesses)
    covered = set()
    for row in witnesses:
        D = row['D']
        assert row['h'] == h
        if 'whole' in row:
            p,v,u = row['whole']
            assert u%p and len(row['valuations']) == h+1
            a,b = {2:(2,1),3:(4,7)}.get(p,(1,p-3))
            assert all(b*(z-v*h)>a*(h-i) for i,z in enumerate(row['valuations'][:-1]))
            shapes = [(d,tuple(w)) for d,w in cur['examples'] if d == D]
            assert shapes
            counts['whole'] += len(shapes)
        else:
            shapes = [(D,tuple(row['W']))]
            if 'mixed' in row:
                assert all((m['A'],m['B'],m['L'],m['threeMinors']) == (2,2,1,1)
                           for m in row['mixed'])
                counts['mixed'] += 1
            elif 'disk' in row:
                disk = row['disk']; p = disk['p']
                a = {2:2,3:4}.get(p,1)
                hull = disk['hull']
                assert disk['good'] == hull[0][0] + sum(j-i for (i,y),(j,z) in zip(hull,hull[1:])
                                           if y-z > 4*a*(j-i))
                assert disk['good']>0
                counts['translated'] += 1
            else:
                assert D==1595 and row['audit']==dict(count=2016,zero=150)
                counts['tie'] += 1
        for chart in shapes:
            assert chart not in covered
            covered.add(chart)
    assert covered == {(d,tuple(w)) for d,w in cur['examples']}
assert counts == dict(whole=52,translated=53,mixed=2,tie=1)
assert sum(d['orders'] for d in base) == 4681
print("All 108 residual charts are covered exactly once: 52 + 53 + 2 + 1.")

def ord5(n):
    assert n
    k = 0
    while n % 5 == 0:
        k += 1
        n //= 5
    return k

Q = [list(map(int,row)) for row in json.loads(Path(st+'1595-joint.json').read_text())]
assert [max(i for i,n in enumerate(row) if n) for row in Q] == [8,6,4,2,0]
assert [min(2*ord5(n)+j for j,n in enumerate(row) if n) for row in Q] == [64,60,56,52,48]
lead = [row[2*(4-i)] for i,row in enumerate(Q)]
assert [ord5(n) for n in lead] == [28,27,26,25,24]
red = [(n//5**(28-i))%5 for i,n in enumerate(lead)]
factor = [1]
for a in (2,2,4,4):
    nxt = [0]*(len(factor)+1)
    for i,c in enumerate(factor):
        nxt[i] = (nxt[i]-a*c)%5
        nxt[i+1] = (nxt[i+1]+c)%5
    factor = nxt
assert red == factor == [4,4,2,3,1]
print("Boundary norm: Gauss valuations, scalar valuations and factorization agree.")
