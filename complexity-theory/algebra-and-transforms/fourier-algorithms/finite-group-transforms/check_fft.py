"""Exact finite examples for the paper on Fourier transforms of finite groups.

Run with Python 3 and SymPy, using ordinary assertion checking:
    python check_fft.py

All arithmetic is exact in Q(i, sqrt(2)).  The checks cover the central
quotient of D8, ordinary S4, and a nontrivial twist of S4 in which the
stabilizer acts by nonmonomial Clifford matrices.  They test identities
on finite examples, not asymptotic circuit bounds.
"""
from itertools import permutations, product
from math import prod

from sympy import I, Matrix, diag, expand, eye, kronecker_product, sqrt, zeros


X = Matrix([[0, 1], [1, 0]])
Y = Matrix([[0, -I], [I, 0]])
Z = diag(1, -1)
ONE = eye(2)
W = [ONE, X, Z, X * Z]  # v = a + 2b labels X^a Z^b on the Klein four group.


def equal(left, right):
    return all(expand(x) == 0 for x in left - right)


def phase(left, right):
    """Recover the scalar relating two nonzero matrices, and check all entries."""
    for c in (1, -1, I, -I):
        if equal(left, c * right):
            return c
    raise AssertionError("Matrices differ by more than a fourth root of unity")


def sign(p):
    return (-1) ** sum(p[j] > p[k] for j in range(len(p)) for k in range(j+1, len(p)))


def standard(p):
    """Permutation action on the basis e_j - e_last of the sum-zero space."""
    n = len(p) - 1
    return Matrix(n, n, lambda i, j: int(i == p[j]) - int(i == p[n]))


def check_table(name, blocks, mul, alpha=None):
    """Check the product on every pair of basis elements and full invertibility."""
    dims = [b.rows for b in next(iter(blocks.values()))]
    table = Matrix([[x for b in row for x in b] for row in blocks.values()])
    assert sum(d*d for d in dims) == len(blocks) == table.cols
    determinant = table.det(method="domain-ge")
    # Character orthogonality fixes the determinant norm even after conjugation.
    assert expand(determinant * determinant.conjugate()) * prod(d**(d*d) for d in dims) == len(blocks)**len(blocks)
    for g, h in product(blocks, repeat=2):
        scalar = 1 if alpha is None else alpha[g, h]
        for a, b, c in zip(blocks[g], blocks[h], blocks[mul(g, h)]):
            assert equal(a * b, scalar * c)
    print(f"{name}: invertible, all {len(blocks)**2} products verified, blocks {dims}")


def check_d8():
    # r^a s^b.  The two central characters take r^2 to +1 and -1.
    group = list(product(range(4), range(2)))

    def mul(g, h):
        a, b = g
        c, d = h
        return ((a + (-1)**b * c) % 4, b ^ d)

    blocks = {}
    for a, b in group:
        scalars = [Matrix([[u**a * v**b]]) for u, v in product((1, -1), repeat=2)]
        blocks[a, b] = scalars + [(I * X)**a * Z**b]
    check_table("D8", blocks, mul)
    # Each central section factor in the negative block is a sign.
    for (a, b), (c, d) in product(product(range(2), repeat=2), repeat=2):
        t = a + (-1)**b * c
        assert equal(blocks[a, b][-1] * blocks[c, d][-1],
                     (-1)**((t // 2) % 2) * blocks[a ^ c, b ^ d][-1])


def compose(p, q):
    return tuple(p[j] for j in q)


def check_grid(group, mul, alpha, identity):
    """Exhaust the length-three closed streams in the multiplication grid."""
    inverse = {g: next(h for h in group if mul(g, h) == identity) for g in group}
    for a, b in product(group, repeat=2):
        c = inverse[mul(a, b)]
        correction = alpha[a, b] * alpha[mul(a, b), c]
        for x in group:
            u, v = mul(x, a), mul(mul(x, a), b)
            assert mul(v, c) == x
            assert alpha[x, a] * alpha[u, b] * alpha[v, c] == correction
    print(f"Grid: all {len(group)**3} closed-stream and starting-value pairs verified")


def check_s4():
    # GL_2(F_2) acts by every permutation of the three nonzero vectors.
    qlist = [(0,) + p for p in permutations((1, 2, 3))]
    identity = qlist[0]
    gens = {(0, 2, 1, 3): (X - Z) / sqrt(2), (0, 1, 3, 2): (Z - Y) / sqrt(2)}
    lift = {identity: ONE}
    todo = [identity]
    while todo:
        p = todo.pop()
        for q, mat in gens.items():
            r = compose(p, q)
            if r not in lift:
                lift[r] = (lift[p] * mat).applyfunc(expand)
                todo.append(r)
    assert set(lift) == set(qlist)
    for p, q in product(qlist, repeat=2):
        assert equal(lift[p] * lift[q], lift[compose(p, q)])

    dense = 0
    for q, u in lift.items():
        assert equal(u.H * u, ONE)
        for v in range(4):
            phase(u * W[v] * u.H, W[q[v]])
        # A monomial or the order-two Fourier matrix up to row and column scales.
        if all(x != 0 for x in u):
            dense += 1
            normalized = Matrix(2, 2, lambda i, j: u[i, j]*u[0, 0]/(u[0, j]*u[i, 0]))
            assert equal(normalized, Matrix([[1, 1], [1, -1]]))
        else:
            assert sum(x != 0 for x in u) == 2
    assert dense == 4
    print(f"Clifford lifts: {dense} scaled Hadamard blocks, {6-dense} monomials")

    def mul(g, h):
        v, p = g
        w, q = h
        return (v ^ p[w], compose(p, q))

    group = list(product(range(4), qlist))
    aff = {(v, q): tuple(v ^ i for i in q) for v, q in group}
    assert len(set(aff.values())) == 24
    s3 = {q: [eye(1), Matrix([[sign(q)]]), standard(tuple(j-1 for j in q[1:]))]
          for q in qlist}
    check_table("S3", s3, compose)
    ordinary = {g: s3[g[1]] + [standard(p), sign(p)*standard(p)] for g, p in aff.items()}
    check_table("S4", ordinary, mul)

    # u_(v,q) maps to W_v U_q tensor q.  Its factor system restricts
    # nontrivially to the abelian translation subgroup (X and Z anticommute).
    mat = {(v, q): W[v] * lift[q] for v, q in group}
    alpha = {(g, h): phase(mat[g] * mat[h], mat[mul(g, h)]) for g, h in product(group, repeat=2)}
    e = (0, identity)
    x, z = (1, identity), (2, identity)
    assert alpha[x, z] == -alpha[z, x]
    assert all(alpha[e, g] == alpha[g, e] == 1 for g in group)
    for a, b, c in product(group, repeat=3):
        assert alpha[a, b] * alpha[mul(a, b), c] == alpha[b, c] * alpha[a, mul(b, c)]
    twisted = {g: [kronecker_product(mat[g], b) for b in s3[g[1]]] for g in group}
    check_table("Twisted S4", twisted, mul, alpha)

    # Check every basis vector via the actual successive transforms.
    for w, p in group:
        output = [zeros(2*b.rows) for b in s3[identity]]
        for q in qlist:
            f = [int((v, q) == (w, p)) for v in range(4)]
            # Two order-two DFTs, written down on the shifted diagonals.
            a = Matrix([[f[0]+f[2], f[1]-f[3]], [f[1]+f[3], f[0]-f[2]]])
            for j, b in enumerate(s3[q]):
                output[j] += kronecker_product(a * lift[q], b)
        assert all(equal(t, u) for t, u in zip(output, twisted[w, p]))
    print("Twisted S4: all cocycle triples and all 24 staged transforms verified")
    check_grid(group, mul, alpha, e)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions by running Python without -O.")
    check_d8()
    check_s4()
