"""
Formal (Schanuel-conditional) enumeration of the values counted by OEIS A198683.

Every value of a parenthesised tower i^i^...^i (principal powers) is written as
    v = exp(q0*L + sum_j q_j * B_j),        L = pi*i,
where q0 is rational (taken mod 2), the q_j are rational and the B_j are
"generator" exponents: complex numbers that are Q-linearly independent modulo
Q*L.  Each generator B_j is itself stored as an exact element of the ring
    R = K[L, exp(q . B)]   (K = Q(i); Puiseux monomials in the exp(B_j)),
i.e. a finite sum of terms  c * L^a * exp(sum_j q_j B_j)  with c in Q(i).

Assuming Schanuel's conjecture, L and exp(B_1),...,exp(B_r) are algebraically
independent (see the paper, Lemma 2), so R is a free ring and Q-linear
dependence among its elements is decided by exact linear algebra on the
coefficient vectors.  Two values are equal iff their keys (q0 mod 2, q)
coincide.

The only numerical input is the branch integer of each principal logarithm,
certified with Arb ball arithmetic (python-flint).

Usage:  python schanuel_a198683.py [--nmax 12] [--prec 800] [--out DIR]
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from fractions import Fraction as F

from flint import acb, arb, ctx

# ---------------------------------------------------------------------------
# Gaussian rationals K = Q(i), as pairs of Fractions.
# ---------------------------------------------------------------------------
ZERO = F(0)


def qi_mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def qi_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def qi_scale(a, s):
    return (a[0] * s, a[1] * s)


def root_of_unity(q0: F):
    """exp(pi*i*q0) as an element of Q(i); requires 2*q0 in Z."""
    q0 = q0 % 2
    if (2 * q0).denominator != 1:
        raise ValueError(f"root of unity exp(pi i * {q0}) is outside Q(i)")
    return {F(0): (F(1), ZERO), F(1, 2): (ZERO, F(1)), F(1): (F(-1), ZERO), F(3, 2): (ZERO, F(-1))}[q0]


# ---------------------------------------------------------------------------
# Ring elements: dict  monomial -> Q(i) coefficient,
#   monomial = (a, qvec) with a = power of L, qvec = tuple(sorted((j, q))) .
# ---------------------------------------------------------------------------

def qvec_add(u, v):
    d = dict(u)
    for j, q in v:
        d[j] = d.get(j, ZERO) + q
    return tuple(sorted((j, q) for j, q in d.items() if q != 0))


def qvec_scale(u, s):
    return tuple((j, q * s) for j, q in u if q * s != 0)


def ring_add_into(acc, elt, scale=(F(1), ZERO)):
    for m, c in elt.items():
        c2 = qi_mul(c, scale)
        if m in acc:
            s = qi_add(acc[m], c2)
            if s[0] == 0 and s[1] == 0:
                del acc[m]
            else:
                acc[m] = s
        elif c2[0] != 0 or c2[1] != 0:
            acc[m] = c2
    return acc


def ring_mul_monomial(elt, zeta, qv):
    """(zeta * exp(qv . B)) * elt."""
    out = {}
    for (a, q), c in elt.items():
        m = (a, qvec_add(q, qv))
        c2 = qi_mul(c, zeta)
        out[m] = qi_add(out.get(m, (ZERO, ZERO)), c2)
    return {m: c for m, c in out.items() if c[0] != 0 or c[1] != 0}


L_ELT = {(1, ()): (F(1), ZERO)}


def ring_to_str(elt, maxterms=6):
    parts = []
    for (a, q), c in sorted(elt.items(), key=lambda t: (t[0][0], t[0][1]))[:maxterms]:
        cs = f"({c[0]}{'+' if c[1] >= 0 else ''}{c[1]}i)"
        ls = "" if a == 0 else ("*L" if a == 1 else f"*L^{a}")
        qs = "" if not q else "*exp(" + "+".join(f"{x}B{j}" for j, x in q) + ")"
        parts.append(cs + ls + qs)
    if len(elt) > maxterms:
        parts.append(f"...(+{len(elt) - maxterms} terms)")
    return " + ".join(parts) if parts else "0"


# ---------------------------------------------------------------------------
# Exact Q-linear algebra over the coordinate space.
# Coordinates: (monomial, part) with part 0 = real part, 1 = imaginary part
# of the Q(i) coefficient.  Basis "atoms": atom 0 = L, atom j+1 = B_j.
# Reduced row echelon form; each row tracks its expression in atoms.
# ---------------------------------------------------------------------------

def to_coords(elt):
    v = {}
    for m, c in elt.items():
        if c[0] != 0:
            v[(m, 0)] = c[0]
        if c[1] != 0:
            v[(m, 1)] = c[1]
    return v


class Echelon:
    def __init__(self):
        self.rows = {}        # pivot coord -> (vec dict, combo dict atom->F)
        self.where = {}       # coord -> set of pivots whose row has nonzero there

    def _index_row(self, piv, vec):
        for c in vec:
            self.where.setdefault(c, set()).add(piv)

    def _unindex_row(self, piv, vec):
        for c in vec:
            s = self.where.get(c)
            if s is not None:
                s.discard(piv)

    def reduce(self, vec, combo):
        vec = dict(vec)
        combo = dict(combo)
        while True:
            hit = None
            for c in vec:
                if c in self.rows:
                    hit = c
                    break
            if hit is None:
                return vec, combo
            rvec, rcombo = self.rows[hit]
            f = vec[hit] / rvec[hit]
            for c, x in rvec.items():
                y = vec.get(c, ZERO) - f * x
                if y == 0:
                    vec.pop(c, None)
                else:
                    vec[c] = y
            for a, x in rcombo.items():
                y = combo.get(a, ZERO) - f * x
                if y == 0:
                    combo.pop(a, None)
                else:
                    combo[a] = y

    def add(self, vec, combo):
        """vec is already fully reduced and nonzero."""
        piv = min(vec, key=lambda c: (c[0][0], len(c[0][1]), str(c)))
        p = vec[piv]
        vec = {c: x / p for c, x in vec.items()}
        combo = {a: x / p for a, x in combo.items()}
        # eliminate piv from existing rows
        for other in list(self.where.get(piv, ())):
            ovec, ocombo = self.rows[other]
            f = ovec[piv]
            self._unindex_row(other, ovec)
            for c, x in vec.items():
                y = ovec.get(c, ZERO) - f * x
                if y == 0:
                    ovec.pop(c, None)
                else:
                    ovec[c] = y
            for a, x in combo.items():
                y = ocombo.get(a, ZERO) - f * x
                if y == 0:
                    ocombo.pop(a, None)
                else:
                    ocombo[a] = y
            self._index_row(other, ovec)
        self.rows[piv] = (vec, combo)
        self._index_row(piv, vec)


# ---------------------------------------------------------------------------
# The engine.
# ---------------------------------------------------------------------------

class Engine:
    def __init__(self, prec_bits: int):
        ctx.prec = prec_bits
        self.PI = arb.pi()
        self.L_num = acb(0, self.PI)
        self.gens = []          # list of ring elements  B_j
        self.gen_num = []       # acb value of B_j
        self.gen_node = []      # (n, idx) of the node that created B_j
        self.ech = Echelon()
        self.ech.add(to_coords(L_ELT), {0: F(1)})
        self.mono_cache = {}
        self.flags = []
        self.margins = []

    # numeric value of exp(qv . B)
    def mono_num(self, qv):
        if qv in self.mono_cache:
            return self.mono_cache[qv]
        s = acb(0)
        for j, q in qv:
            s += self.gen_num[j] * acb(arb(q.numerator) / q.denominator)
        r = s.exp()
        self.mono_cache[qv] = r
        return r

    def ring_num(self, elt):
        tot = acb(0)
        for (a, qv), c in elt.items():
            t = acb(arb(c[0].numerator) / c[0].denominator, arb(c[1].numerator) / c[1].denominator)
            if a:
                t *= self.L_num ** a
            if qv:
                t *= self.mono_num(qv)
            tot += t
        return tot

    def lin_num(self, qv):
        """numeric value of sum_j q_j B_j."""
        s = acb(0)
        for j, q in qv:
            s += self.gen_num[j] * acb(arb(q.numerator) / q.denominator)
        return s

    def lin_elt(self, qv):
        """ring element sum_j q_j B_j."""
        acc = {}
        for j, q in qv:
            ring_add_into(acc, self.gens[j], (q, ZERO))
        return acc

    def classify(self, elt, node):
        """Return key (q0 mod 2, qvec) of exp(elt); may create a generator."""
        vec, combo = self.ech.reduce(to_coords(elt), {})
        if not vec:
            # elt = -sum combo[a] * atom_a  (combo tracks negated multiples)
            q0 = -combo.get(0, ZERO)
            qv = tuple(sorted((a - 1, -x) for a, x in combo.items() if a != 0 and x != 0))
            return (q0 % 2, qv), False
        j = len(self.gens)
        self.gens.append(elt)
        self.gen_num.append(self.ring_num(elt))
        self.gen_node.append(node)
        # invariant of reduce():  vec = elt + sum_a combo[a]*atom_a, and elt = atom_{j+1}
        combo[j + 1] = F(1)
        self.ech.add(vec, combo)
        return (F(0), ((j, F(1)),)), True

    def log_of(self, key, node):
        """Principal Log of the value with given key, as (ring element, q0', certified?)."""
        q0, qv = key
        if not qv:
            # root of unity exp(pi i q0); principal argument pi*t with t in (-1,1]
            t = q0 % 2
            if t > 1:
                t -= 2
            return {(1, ()): (t, ZERO)} if t != 0 else {}, t, "exact"
        X = self.lin_num(qv)
        tb = X.imag / self.PI + arb(q0.numerator) / q0.denominator
        # find integer m with  t - 2m in (-1, 1]
        # m = floor((t+1)/2), certified only if the ball (t+1)/2 avoids the integers
        u = (tb + 1) / 2
        fl = u.floor()
        try:
            m = int(fl.unique_fmpz())
        except Exception:
            m = None
        if m is None:
            self.flags.append(("branch-ambiguous", node, str(tb)))
            raise RuntimeError(f"cannot certify branch at node {node}: t={tb}")
        # need -1 < t-2m <= 1 strictly certified: u not touching integers m, m+1
        lo_ok = (u > m)
        hi_ok = (u < m + 1)
        if not (lo_ok and hi_ok):
            self.flags.append(("branch-boundary", node, str(tb)))
            raise RuntimeError(f"branch boundary not certified at node {node}: t={tb}")
        q0p = q0 - 2 * m
        # certified lower bound on the distance of Im(Log)/pi from the cut points +-1
        margin = 2 * min(float((u - m).lower()), float((m + 1 - u).lower()))
        self.margins.append((node, margin))
        elt = self.lin_elt(qv)
        ring_add_into(elt, {(1, ()): (q0p, ZERO)})
        return elt, q0p, "certified"


def run(nmax: int, prec: int, verbose=True, symbolic_m=False):
    eng = Engine(prec)
    # level 1: i = exp(L/2)
    I_KEY = (F(1, 2), ())
    levels = {1: [I_KEY]}
    reps = {1: ["i"]}
    level_info = {1: [dict(expr="i", key=I_KEY, k=None, ia=None, ib=None)]}
    logs = {}          # key -> (ring element, q0')
    counts = {1: 1}
    cand12 = []
    sym_pending = []
    sym_tb = {}
    t0 = time.time()
    for n in range(2, nmax + 1):
        seen = {}
        out = []
        outrep = []
        cands = []
        for k in range(1, n):
            for ia, ka in enumerate(levels[k]):
                if ka not in logs:
                    try:
                        logs[ka] = eng.log_of(ka, (k, ia))
                    except RuntimeError:
                        if not symbolic_m:
                            raise
                        # branch integer m not certifiable: Log a = (formal part) + 2 m L, m unknown
                        q0, qv = ka
                        elt = eng.lin_elt(qv)
                        ring_add_into(elt, {(1, ()): (q0, ZERO)})
                        tb = eng.lin_num(qv).imag / eng.PI + arb(q0.numerator) / q0.denominator
                        logs[ka] = (elt, q0, "symbolic-m")
                        sym_tb[ka] = tb   # the unknown m satisfies  t - 2m in (-1, 1]
                        eng.flags.append(("symbolic-m", (k, ia)))
                la, _, status = logs[ka]
                for ib, kb in enumerate(levels[n - k]):
                    zeta = root_of_unity(kb[0])
                    E = ring_mul_monomial(la, zeta, kb[1])
                    node = (n, len(cands))
                    key, new = eng.classify(E, node)
                    if status == "symbolic-m":
                        # true exponent = E + 2 m * v_b * L.  Supported when v_b = zeta in {+-1,+-i}:
                        #   zeta = +-1 : shifts q0 by an even integer -> key unchanged;
                        #   zeta = +-i : adds +-4m to the coefficient of B_0 = (i/2) L.
                        assert kb[1] == (), "symbolic branch only supported for root-of-unity exponents"
                        assert eng.gens[0] == {(1, ()): (ZERO, F(1, 2))}
                        if zeta[1] != 0:
                            sym_pending.append((n, len(cands), key, zeta, sym_tb[ka]))
                            key = ("SYMBOLIC", n, len(cands))
                    cands.append(dict(k=k, ia=ia, ib=ib, key=key, new=new, nterms=len(E), E=E))
                    if key not in seen:
                        seen[key] = len(out)
                        out.append(key)
                        outrep.append(f"({reps[k][ia]}^{reps[n-k][ib]})")
        # a symbolic candidate with base key K (shifted by 4m along B_0) can equal another
        # candidate only if that candidate's key differs from K by a multiple of 4 in the
        # B_0 coordinate and agrees elsewhere; check that this never happens.
        for (nn, ci, K, z, tb) in [t for t in sym_pending if t[0] == n]:
            q0, qv = K
            rest = tuple((j, q) for j, q in qv if j != 0)
            b0 = dict(qv).get(0, ZERO)
            for K2 in seen:
                if K2[0] == "SYMBOLIC" or K2[0] != q0:
                    continue
                if tuple((j, q) for j, q in K2[1] if j != 0) == rest:
                    d = dict(K2[1]).get(0, ZERO) - b0
                    # equality needs 4*m*s = d with s = Im(zeta) = +-1
                    mc = d / (4 * z[1])
                    if mc.denominator == 1:
                        # excluded if t - 2*mc is certainly outside (-1, 1]
                        w = tb - 2 * int(mc)
                        if not (w > 1 or w < -1):
                            raise RuntimeError(f"symbolic candidate {(nn, ci)} may coincide with {K2}")
                        eng.flags.append(("collision-excluded-by-branch-bound", (nn, ci), int(mc)))
            eng.flags.append(("symbolic-candidate-isolated-for-all-m", (nn, ci)))
        levels[n] = out
        reps[n] = outrep
        counts[n] = len(out)
        if n == nmax:
            cand12 = cands
        if verbose:
            print(f"n={n}: candidates={len(cands)} distinct={len(out)} gens={len(eng.gens)} "
                  f"t={time.time()-t0:.1f}s", flush=True)
    return eng, levels, reps, counts, cand12, logs


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--nmax", type=int, default=12)
    ap.add_argument("--prec", type=int, default=800)
    ap.add_argument("--symbolic-m", action="store_true",
                    help="allow uncertifiable branch integers (kept as an unknown integer m)")
    args = ap.parse_args()
    eng, levels, reps, counts, cands, logs = run(args.nmax, args.prec, symbolic_m=args.symbolic_m)
    print("flags:", eng.flags)
    print(json.dumps(counts))
