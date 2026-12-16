"""Explicit tiny instance of the incidence contraction in Lemma 5.

Build two position blocks and two variable blocks. The ordered incidence
lists of each cell are fixed before choosing any positions. With the
profile fixed, compute the contraction by enumerating the port bits.
"""
from itertools import product, combinations
from collections import defaultdict
from math import comb
from random import Random


def ids(mask):
    return [i for i in range(mask.bit_length()) if mask >> i & 1]


def contract(polys, target, P):
    modulus = 2**P
    # Variables 0,1 on left variable block and 2,3 on right variable block.
    positions = [range(2),range(2,4)]
    cells = [[[] for _ in range(2)] for _ in range(2)]
    for r,block in enumerate(positions):
        for i in block:
            for u,m in enumerate(polys[i]):
                for v in ids(m):
                    cells[r][v//2].append((i,u,v))
    # Local nonzero entries keyed by profile, then by cell ranks.
    tables = [defaultdict(lambda:defaultdict(int)) for _ in range(2)]
    for r,block in enumerate(positions):
        for pick in product(*[range(1<<len(polys[i])) for i in block]):
            used = {(i,u) for i,A in zip(block,pick) for u in ids(A)}
            J = sum(bool(mask) for mask in pick)
            extra = len(used)-J
            if J>target or extra>=P:
                continue
            sizes,ports = [],[]
            for cell in cells[r]:
                selected = tuple(i for i,(pos,u,v) in enumerate(cell) if (pos,u) in used)
                sizes.append(len(selected))
                ranks = list(combinations(range(len(cell)),len(selected)))
                ports.append(ranks.index(selected))
            tables[r][J,extra,tuple(sizes)][tuple(ports)] += (-2)**extra
    ans = 0
    profiles = assignments = 0
    for A,B in product(*tables):
        if A[0]+B[0]!=target or A[1]+B[1]>=P:
            continue
        profiles += 1
        enc = [list(combinations(range(len(cells[r][t])),prof[2][t]))
               for r,prof in enumerate([A,B]) for t in range(2)]
        widths = [(len(E)-1).bit_length() for E in enc]
        for rank in product(*(range(1<<w) for w in widths)):
            assignments += 1
            if any(i>=len(opts) for i,opts in zip(rank,enc)):
                continue
            val = tables[0][A].get(rank[:2],0) * tables[1][B].get(rank[2:],0)
            if not val:
                continue
            for t in range(2):
                touched = set()
                for r in range(2):
                    port = 2*r+t
                    for i in enc[port][rank[port]]:
                        touched.add(cells[r][t][i][2])
                val *= 1<<(2-len(touched))
            ans += val
    return ans%modulus,profiles,assignments


if __name__ == "__main__":
    rng = Random(817)
    count = profiles = ports = 0
    for _ in range(30):
        polys = [[rng.choice([0,1,2,3,4,5,6,8,9,10,12])
                  for _ in range(rng.randrange(4))] for _ in range(4)]
        wt = [sum(sum(m&x==m for m in p)%2 for p in polys) for x in range(16)]
        for P in (2,5):
            for j in range(5):
                got,t,q = contract(polys,j,P)
                profiles += t
                ports += q
                count += 1
                assert got == sum(comb(w,j) for w in wt)%(1<<P)
    print(f"Incidence networks: {count} comparisons, {profiles} profiles, {ports} port assignments")

