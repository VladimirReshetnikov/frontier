"""Independent, arbitrary-precision replay of T57 §5, Lemma 5.2 only.

All calculations use Python integers. No external search log, candidate
partition list, floating-point operation or user-supplied executable is used.
"""
from itertools import combinations, combinations_with_replacement, permutations, product

N = 1024
V = ((1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1))
EDGES = list(combinations(range(4), 2))
MON = list(combinations_with_replacement(range(6), 3))


def partitions():
    # Surjections in order of first occurrence, exactly as in canonical.
    for labels in product(range(4), repeat=6):
        if len(set(labels)) == 4 and sorted(range(4), key=labels.index) == list(range(4)):
            yield labels


def cubics(sign):
    # Linear forms in (1,d,v,x,y,|z|), d = 1-u. The rows of M are explicit.
    A, B, C = (1,-1,-1,0,0,0), (1,-1,1,0,0,0), (1,2,0,0,0,0)
    X, Y, Z = (0,0,0,1,0,0), (0,0,0,0,1,0), (0,0,0,0,0,sign)
    M = ((A,Z,Y), (Z,B,X), (Y,X,C))
    # twice p_ij = (Vj - Vi)^t M Vj / 2
    p2 = {}
    for i, j in permutations(range(4), 2):
        p2[i,j] = [sum((V[j][r]-V[i][r])*V[j][s]*M[r][s][h]
                       for r,s in product(range(3), repeat=2)) // 2 for h in range(6)]
    result = []
    for labels in partitions():
        groups = [[[0]*6 for _ in range(4)] for _ in range(4)]
        for (i,j), block in zip(EDGES, labels):
            for h in range(6):
                groups[block][i][h] += p2[i,j][h]
                groups[block][j][h] += p2[j,i][h]
        # Convert the first three normals to coordinates in n1,n2,n3.
        rows = [[[(h, x-z) for h,(x,z) in enumerate(zip(g[t],g[0])) if x != z]
                 for t in (1,2,3)] for g in groups[:3]]
        # The determinant of the doubled rows is 8 D.
        co = dict.fromkeys(MON, 0)
        for a,b,c in permutations(range(3)):
            parity = (-1)**((a>b)+(a>c)+(b>c))
            for (h,x),(k,y),(m,z) in product(rows[0][a],rows[1][b],rows[2][c]):
                co[tuple(sorted((h,k,m)))] += parity*x*y*z
        result.append([(t, co[key]) for t,key in enumerate(MON) if co[key]])
    if len(result) != 65:
        raise ValueError("incomplete partition enumeration")
    return result


def replay(sign):
    polys = cubics(sign)
    stack = [((N,0,0,0,0,0), (N,N,N,2*N,2*N,2*N), 0)]
    visited = leaves = deepest = 0
    while stack:
        a,b,depth = stack.pop()
        deepest = max(deepest, depth)
        visited += 1
        leaves += 1
        _,d,v,x,y,z = a
        _,D,W,X,Y,Z = b
        if d+v >= N or v > 3*D:
            continue
        A,B,C = N-d-v, N-d+W, N+2*D
        if x*x >= B*C or y*y >= A*C or z*z >= A*B:
            continue
        # Bounds on det M times N^3. The diagonal product decreases in d,v.
        def diag(i,j):
            return N**3-3*N*i*i+2*i**3-(N+2*i)*j*j
        left, right = sorted((2*sign*x*y*z, 2*sign*X*Y*Z))
        upper = (diag(d,v)+right-max(0,N-D-W)*x*x-max(0,N-D+v)*y*y-(N+2*d)*z*z)
        base = (73*N+9*(2*d+x+y+3*z))*N*N
        if 104*upper <= base:
            continue
        # A counterexample requires det M > cost/104. Floor only weakens the bound.
        lower = diag(D,W)+left-A*X*X-B*Y*Y-C*Z*Z
        threshold = 40*max(lower, base//104)
        lo = [a[i]*a[j]*a[k] for i,j,k in MON]
        hi = [b[i]*b[j]*b[k] for i,j,k in MON]
        for poly in polys:
            # The variables are nonnegative. Every monomial lies in [lo,hi].
            low = high = 0
            for idx, c in poly:
                low += c*(lo[idx] if c > 0 else hi[idx])
                high += c*(hi[idx] if c > 0 else lo[idx])
            if max(high, -low) >= threshold:
                j = max(range(1,6), key=lambda i:b[i]-a[i])
                if b[j]-a[j] <= 1:
                    raise ArithmeticError(f"unresolved box {a} {b}")
                m = (a[j]+b[j])//2
                stack.extend(((a, b[:j]+(m,)+b[j+1:], depth+1),
                              (a[:j]+(m,)+a[j+1:], b, depth+1)))
                leaves -= 1
                break
    return visited, leaves, deepest


def check():
    record = []
    for sign, expected in ((1, (11731,5866,28)), (-1, (25139,12570,36))):
        stats = replay(sign)
        if stats != expected:
            raise ArithmeticError(f"unexpected traversal {stats} for sign {sign}")
        record.append(f"sign {sign:+}   nodes {stats[0]}   leaves {stats[1]}   depth {stats[2]}")
    return "\n".join(record)


if __name__ == "__main__":
    print(check())
