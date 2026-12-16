#!/usr/bin/env python3
"""Exact checker for the paired-excursion depth certificate (Python integers only).

No numerical optimizer, floating-point arithmetic, or third-party package is used.
For tau=10/7 (main result) or tau=7/5 (optional comparison), this checks:

  a_0 >= a_1 >= a_2 >= a_3 >= 0, sum(a_i)=2, (1+a_i)^2 <= 3*tau;
  Y_ii=0, sum_j Y_ij=3;
  max(0,a_i+a_j-(tau-1)) <= Y_ij <= a_j+min(1,tau/(1+a_i)) (i != j)

imply sum of the eight oriented triangle products >= 4*tau.

The upper caps follow from the absence of a one-contact corner with T>=tau.
The lower caps follow from the absence of an individual paired-excursion
competitor with determinant factor 1+b>=tau.  The geometric manuscript proves
these implications before using this finite theorem.  Row vertices eliminate
all contact variables, leaving only the sorted depth simplex for subdivision.

Usage: python3 verify_depth_lower.py [depth_lower_10_7.bin | depth_lower_7_5.bin]
"""
import hashlib
import itertools
import pathlib
import sys
import time

if not __debug__:
    raise RuntimeError("Run without Python -O or -OO: this verifier uses assertion checks.")


def ceil_div(a, b):
    return -((-a) // b)


def contract(box, q, amax):
    b = [list(t) for t in box]
    # Each update is a necessary consequence of sorting, the depth cap, and sum=2.
    for _ in range(8):
        for i in range(4):
            b[i][0] = max(0, b[i][0])
            b[i][1] = min(amax, b[i][1])
        for i in range(3):
            b[i][0] = max(b[i][0], b[i+1][0])
            b[i+1][1] = min(b[i+1][1], b[i][1])
        for i in range(4):
            others = [j for j in range(4) if j != i]
            b[i][0] = max(b[i][0], 2*q - sum(b[j][1] for j in others))
            b[i][1] = min(b[i][1], 2*q - sum(b[j][0] for j in others))
            b[i][0] = max(b[i][0], (2*q-sum(b[j][1] for j in range(i))) // (4-i))
            b[i][1] = min(b[i][1], ceil_div(2*q-sum(b[j][0] for j in range(i+1,4)), i+1))
    return b


def row_vertices(box, i, num, den, q):
    """Enclose all row-polytope vertices with both lower and upper caps."""
    others = [j for j in range(4) if j != i]
    caplo, caphi, baselo, basehi = [0]*4,[0]*4,[0]*4,[0]*4
    numerator = num*q*q
    d_lo = (num-den)*q // den
    d_hi = ceil_div((num-den)*q,den)
    for j in others:
        caplo[j] = box[j][0]+min(q,numerator//(den*(q+box[i][1])))
        caphi[j] = box[j][1]+min(q,ceil_div(numerator,den*(q+box[i][0])))
        baselo[j] = max(0,box[i][0]+box[j][0]-d_hi)
        basehi[j] = max(0,box[i][1]+box[j][1]-d_lo)
        if baselo[j]>caphi[j]:
            return ()
    vertices = []
    for free in others:
        fixed = [j for j in others if j != free]
        for bits in itertools.product((0,1), repeat=2):
            lo,hi = [0]*4,[0]*4
            for j,bit in zip(fixed,bits):
                lo[j],hi[j] = (caplo[j],caphi[j]) if bit else (baselo[j],basehi[j])
            residual_lo,residual_hi = 3*q-sum(hi),3*q-sum(lo)
            if residual_hi<baselo[free] or residual_lo>caphi[free]:
                continue
            lo[free],hi[free] = max(baselo[free],residual_lo),min(caphi[free],residual_hi)
            if lo[free]>hi[free]:
                continue
            vertices.append(tuple(lo))
    return tuple(set(vertices))


def triangle(rows, i, j, k):
    return rows[i][j]*rows[j][k]*rows[k][i] + rows[i][k]*rows[k][j]*rows[j][i]


def good(box, num, den, q):
    rows = [row_vertices(box, i, num, den, q) for i in range(4)]
    # If a list is empty, vertex coverage implies no feasible row polytope
    # at any depth in this box; the universal assertion is then vacuous.
    threshold = 4*num*q**3
    for a,b,c,d in itertools.product(*rows):
        # Expanded independently from the C++ evaluator; every factor is nonnegative.
        total = (a[1]*b[2]*c[0] + a[2]*c[1]*b[0]
                 +a[1]*b[3]*d[0] + a[3]*d[1]*b[0]
                 +a[2]*c[3]*d[0] + a[3]*d[2]*c[0]
                 +b[2]*c[3]*d[1] + b[3]*d[2]*c[1])
        if den*total < threshold:
            return False
    return True


def verify(path):
    started = time.monotonic()
    raw = pathlib.Path(path).read_bytes()
    header, tree = raw.split(b'\n', 1)
    fields = header.decode('ascii').split()
    assert len(fields)==5 and fields[0]=='DEPTH2', 'wrong header'
    num, den, q, amax = map(int, fields[1:])
    assert (num,den) in ((7,5),(10,7)), 'unexpected threshold; this verifier is pinned to the paper thresholds'
    assert q == 2**26, 'unexpected fixed-point scale'
    assert 0 < num < 2*den and q > 0 and 0 < amax < 2*q
    # All actual depths obey (1+a_i)^2 <=3tau; this validates the root cap.
    assert den*(q+amax)**2 >= 3*num*q*q
    assert den*(q+amax-1)**2 < 3*num*q*q, 'cap is not the stated ceiling'
    stack = [([[0,amax] for _ in range(4)],0)]
    pos = nodes = leaves = empty = maxdepth = 0
    while stack:
        b, depth = stack.pop()
        b = contract(b, q, amax)
        assert pos < len(tree), 'incomplete tree'
        token = tree[pos]; pos += 1; nodes += 1; maxdepth=max(maxdepth,depth)
        is_empty = any(lo>hi for lo,hi in b)
        if token == 0:
            assert is_empty, ('false empty leaf',pos,b)
            empty += 1
        elif token == 1:
            assert not is_empty and good(b,num,den,q), ('false good leaf',pos,b)
            leaves += 1
        else:
            assert 2 <= token <= 5 and not is_empty, ('invalid split',pos,token)
            coord = token-2
            lo,hi=b[coord];mid=(lo+hi)//2
            assert lo<mid<hi, ('invalid split midpoint',pos,b)
            left=[t[:] for t in b];right=[t[:] for t in b]
            left[coord][1]=mid;right[coord][0]=mid
            stack.append((right,depth+1));stack.append((left,depth+1))
    assert pos == len(tree), 'unused certificate bytes'
    assert nodes == 2*(leaves+empty)-1
    print('VERIFIED paired-excursion depth-only finite theorem')
    print(f'tau={num}/{den}; scale={q}; depth_cap={amax}/{q}')
    print(f'nodes={nodes}; good_leaves={leaves}; empty_leaves={empty}; maximum_depth={maxdepth}')
    print('All arithmetic comparisons used Python integers only.')
    print('SHA256',hashlib.sha256(raw).hexdigest())
    print(f'elapsed_seconds={time.monotonic()-started:.3f}')

if __name__=='__main__':
    if len(sys.argv)>2:
        raise SystemExit('Usage: python3 verify_depth_lower.py [depth_lower_10_7.bin | depth_lower_7_5.bin]')
    verify(sys.argv[1] if len(sys.argv)>1 else 'depth_lower_10_7.bin')
