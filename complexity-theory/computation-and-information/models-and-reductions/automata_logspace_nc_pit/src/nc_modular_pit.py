"""
Telescoping Factorial-LCM Denominator Law and Small-Prime O(log(nsB))-Bit Modular
Hitting Lists for Noncommutative Formulas and Acyclic ABPs (Theorem 1.4, building
on OpenAI 116.2 universal rational iterated-integral hitting matrices).
"""

from __future__ import annotations
from fractions import Fraction
from itertools import permutations
import math
from typing import Callable, Dict, List, Tuple


def lcm_upto(n: int) -> int:
    ans = 1
    for i in range(1, n + 1):
        ans = (ans * i) // math.gcd(ans, i)
    return ans


def universal_clearing_denominator(n: int, d: int) -> int:
    """
    Theorem 1.4(a): Exact universal integer denominator
      Lambda_{n, d} = (d - 1)! * lcm(1, 2, ..., n)^{d - 1}
    clearing EVERY denominator of f(T_1, ..., T_n) e_0 in Q^d for every integer-coefficient
    noncommutative polynomial f in Z<x_1, ..., x_n>!
    """
    assert n >= 1 and d >= 1
    return math.factorial(d - 1) * (lcm_upto(n) ** (d - 1))


def build_rational_hitting_tuple(n: int, d: int) -> List[List[List[Fraction]]]:
    """
    OpenAI 116.2 explicit rational hitting tuple T_1, ..., T_n in Mat_d(Q):
      (T_i)_{r, q} = (-1)^{r - q - 1} / (r * i^{r - q})   for 0 <= q < r < d,
                     0                                     for 0 <= r <= q < d.
    Here i is 1-indexed in {1, ..., n}.
    """
    mats: List[List[List[Fraction]]] = []
    for i in range(1, n + 1):
        mat = [[Fraction(0) for _ in range(d)] for _ in range(d)]
        for r in range(1, d):
            for q in range(r):
                num = -1 if ((r - q - 1) & 1) else 1
                den = r * (i ** (r - q))
                mat[r][q] = Fraction(num, den)
        mats.append(mat)
    return mats


def build_modular_hitting_tuple(n: int, d: int, p: int) -> List[List[List[int]]]:
    """
    Theorem 1.4(b): Reduces T_1, ..., T_n modulo any prime p > max(n, d - 1).
    Every entry is an O(log p)-bit residue in F_p!
    """
    assert p > max(n, d - 1), f"Prime p={p} must exceed max(n={n}, d-1={d-1})"
    mats: List[List[List[int]]] = []
    inv_r = [0] + [pow(r, p - 2, p) for r in range(1, d)]
    inv_i = [0] + [pow(i, p - 2, p) for i in range(1, n + 1)]
    for i in range(1, n + 1):
        mat = [[0] * d for _ in range(d)]
        for r in range(1, d):
            ir = inv_r[r]
            ii_pow = 1
            # Walk q = r-1, r-2, ..., 0 so r - q = 1, 2, ..., r
            for step in range(1, r + 1):
                q = r - step
                ii_pow = (ii_pow * inv_i[i]) % p
                sgn = (p - 1) if ((step - 1) & 1) else 1
                mat[r][q] = (sgn * ir * ii_pow) % p
        mats.append(mat)
    return mats


def apply_word_rational_column(
    mats: List[List[List[Fraction]]], word: Tuple[int, ...]
) -> List[Fraction]:
    """Computes T_{i_1} ... T_{i_k} e_0 in Q^d using O(d) rational vector storage."""
    d = len(mats[0])
    vec = [Fraction(1 if r == 0 else 0) for r in range(d)]
    for var_idx in reversed(word):
        T = mats[var_idx]
        nxt = [Fraction(0) for _ in range(d)]
        for r in range(1, d):
            s = Fraction(0)
            row = T[r]
            for q in range(r):
                if vec[q] != 0:
                    s += row[q] * vec[q]
            nxt[r] = s
        vec = nxt
    return vec


class NCFormulaNode:
    """AST node for a noncommutative formula over Z<x_0, ..., x_{n-1}>."""

    def __init__(self, op: str, val: int = 0, left: "NCFormulaNode | None" = None, right: "NCFormulaNode | None" = None):
        self.op = op  # 'const', 'var', 'add', 'sub', 'mul'
        self.val = val
        self.left = left
        self.right = right

    def size(self) -> int:
        if self.op in ("const", "var"):
            return 1
        assert self.left is not None and self.right is not None
        return 1 + self.left.size() + self.right.size()

    def eval_on_vector_mod_p(
        self, mats_mod_p: List[List[List[int]]], vec: List[int], p: int
    ) -> List[int]:
        """
        Evaluates f(T_1 mod p, ..., T_n mod p) * vec in F_p^d using ONLY d-element
        column vectors (never forming d x d matrix-matrix products!).
        Notice (f * g)(T) * v == f(T) * (g(T) * v)!
        """
        d = len(vec)
        if self.op == "const":
            c = self.val % p
            return [(c * x) % p for x in vec]
        if self.op == "var":
            T = mats_mod_p[self.val]
            out = [0] * d
            for r in range(1, d):
                row = T[r]
                acc = 0
                for q in range(r):
                    if vec[q]:
                        acc += row[q] * vec[q]
                out[r] = acc % p
            return out
        assert self.left is not None and self.right is not None
        if self.op == "add":
            vl = self.left.eval_on_vector_mod_p(mats_mod_p, vec, p)
            vr = self.right.eval_on_vector_mod_p(mats_mod_p, vec, p)
            return [(vl[r] + vr[r]) % p for r in range(d)]
        if self.op == "sub":
            vl = self.left.eval_on_vector_mod_p(mats_mod_p, vec, p)
            vr = self.right.eval_on_vector_mod_p(mats_mod_p, vec, p)
            return [(vl[r] - vr[r]) % p for r in range(d)]
        if self.op == "mul":
            vr = self.right.eval_on_vector_mod_p(mats_mod_p, vec, p)
            return self.left.eval_on_vector_mod_p(mats_mod_p, vr, p)
        raise ValueError(f"Unknown op {self.op}")


def next_primes_above(threshold: int, count: int) -> List[int]:
    out: List[int] = []
    cand = max(2, threshold + 1)
    while len(out) < count:
        is_p = True
        r = int(math.isqrt(cand))
        for div in range(2, r + 1):
            if cand % div == 0:
                is_p = False
                break
        if is_p:
            out.append(cand)
        cand += 1
    return out


def standard_polynomial_amitsur_levitzki(k: int) -> NCFormulaNode:
    """
    Constructs the degree-k standard noncommutative polynomial
      S_k(x_0, ..., x_{k-1}) = sum_{pi in S_k} sgn(pi) x_{pi(0)} ... x_{pi(k-1)}.
    By the Amitsur-Levitzki Theorem (1950), S_{2r} vanishes identically on ALL r x r
    matrices over EVERY commutative ring, yet is nonzero in Z<x_0, ..., x_{2r-1}>!
    """
    terms: List[NCFormulaNode] = []
    for perm in permutations(range(k)):
        inv = 0
        for i in range(k):
            for j in range(i + 1, k):
                if perm[i] > perm[j]:
                    inv += 1
        sgn = -1 if (inv & 1) else 1
        prod = NCFormulaNode("var", perm[0])
        for idx in perm[1:]:
            prod = NCFormulaNode("mul", left=prod, right=NCFormulaNode("var", idx))
        if sgn == -1:
            prod = NCFormulaNode("mul", left=NCFormulaNode("const", -1), right=prod)
        terms.append(prod)
    acc = terms[0]
    for t in terms[1:]:
        acc = NCFormulaNode("add", left=acc, right=t)
    return acc
