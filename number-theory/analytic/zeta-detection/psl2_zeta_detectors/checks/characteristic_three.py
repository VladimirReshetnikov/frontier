"""Check the characteristic-three identity directly by conjugacy-class sums.

All entries are exact. The check uses induced-character class intersection
counts, independently of the inner-product proof in the paper.
"""
from fractions import Fraction


def verify(f):
    q = 3**f
    a, b = (q - 1) // 2, (q + 1) // 2
    order = q * a * (q + 1)
    k = 1 + 2 * q // 3
    split_involution = int(a % 2 == 0)
    # Each row gives the centralizer order, the # of elements in T_s,
    # the sign sum in N_s, the combined two tetrahedral character sums,
    # and the # of fixed points in the projective-line action.
    rows = {
        "identity": (order, 1, 1, 4, q + 1),
        "unipotent/square": (q, 0, 0, -8, 1),
        "unipotent/nonsquare": (q, 0, 0, -8, 1),
        "involution": (
            2 * (a if split_involution else b),
            split_involution,
            split_involution - a,
            12,
            2 * split_involution,
        ),
    }
    if a > 2:
        rows["split/noninvolution"] = (a, 2, 2, 0, 2)
    if b > 2:
        rows["nonsplit/noninvolution"] = (b, 0, 0, 0, 0)
    for label, (centralizer, torus, normalizer, tetrahedra, fixed) in rows.items():
        lhs = k * Fraction(centralizer * torus, a)
        if label == "identity":
            lhs -= order
        rhs = (
            2 * Fraction(centralizer * normalizer, 2 * a)
            + Fraction(centralizer * tetrahedra, 12)
            + (k - 1) * fixed
        )
        assert lhs == rhs, (q, label, lhs, rhs)
    return len(rows)


if __name__ == "__main__":
    checks = sum(verify(f) for f in range(1, 33))
    print(f"{checks} class-type identities verified for q=3^f, 1 <= f <= 32")
