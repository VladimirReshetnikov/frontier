"""Check the sharp nine-plan time and augmented-space minimax certificate."""
from itertools import combinations, permutations
from fractions import Fraction
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Enable assertions to verify the proof.")

def make_rows(lines):
    # Postorder splits followed by the three-way join.
    groups=[]
    def split(t):
        if len(t)>1:
            a,b=t[:len(t)//2],t[len(t)//2:]
            split(a)
            split(b)
            groups.append([a,b,set(range(10))-set(t)])
    for line in lines:
        split(line)
    groups.append(lines)
    assert sorted(sum(lines,[]))==list(range(10))
    triples=sorted(set(permutations((0,1400007,1400007))) |
                   set(permutations((750000,1175014,1400000))))
    rows=[]
    for a,b,c in groups:
        # Map each between-block edge to its corresponding (AB, AC, BC) axis.
        edge_map={tuple(sorted((x,y))): j
                  for j,(left,right) in enumerate([(a,b),(a,c),(b,c)])
                  for x in left for y in right}
        rows.extend(tuple((w+(0,))[edge_map.get(e,3)] for e in combinations(range(10),2))
                    for w in triples)
    boundaries={}
    for j,row in enumerate(rows):
        if max(row)==1400007:
            boundaries.setdefault(tuple(1470000 if x else 0 for x in row),j)
    assert len(rows)==72 and len(boundaries)==17
    return rows+list(boundaries),list(range(72))+list(boundaries.values())


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def check(doc):
    data=json.loads((doc/'support_consistency_certificate.json').read_text())
    opt=json.loads((doc/'exact_optimal_weights.json').read_text())
    rows,source=zip(*(make_rows(plan) for plan in data['plans']))
    indices=opt['chosen_supports']
    assert indices==[67,67,69,69,67,69,67,69,69]
    w=opt['mixing_weights']
    W=sum(w)
    assert min(w)>0 and W==opt['mixing_denominator']
    L=1400000
    projected=[sum(wi*rows[i][indices[i]][e] for i,wi in enumerate(w)) for e in range(45)]
    sharp=Fraction(dot(projected,projected),(W*L)**2)
    assert sharp==Fraction(opt['U'])
    for i,j in enumerate(indices):
        assert Fraction(dot(rows[i][j],projected),W*L**2)==sharp
    P=data['potential_denominator']
    pots=data['potentials']
    assert data['pairs']==[list(x) for x in combinations(range(9),2)]
    sums=[[0]*89 for _ in rows]
    diag=[[wi**2*dot(x,x) for x in menu] for wi,menu in zip(w,rows)]
    total=0
    D=8*(W*L)**2
    for k,(i,j) in enumerate(data['pairs']):
        left,right=([D*pots[f'{k},{a}'][t]+P*diag[a][b] for b,t in enumerate(source[a])]
                    for a in (i,j))
        for a in (i,j):
            for b,t in enumerate(source[a]):
                sums[a][b]+=pots[f'{k},{a}'][t]
        cross=16*P*w[i]*w[j]
        def score(u,v):
            return left[u]+right[v]+cross*dot(rows[i][u],rows[j][v])
        best=max(score(u,v) for u in range(89) for v in range(89))
        assert best==score(indices[i],indices[j]),(i,j)
        total+=best
    assert not any(any(row) for row in sums)
    print("Excess",float(Fraction(total,D*P)-sharp))
    assert Fraction(total,D*P)==sharp
    print('Squared optimum',sharp)


if __name__=='__main__':
    check(Path(__file__).resolve().parents[2]/'3sat_consistency'/'data')
