"""
Schanuel-conditional enumeration of A198683 past n = 12, with unknown branch integers.

Extension of schanuel_a198683.py.  When the branch integer m of a principal
logarithm cannot be certified (the imaginary part of the exponent is astronomically
large), it is kept as an unknown integer  mu = -m,  so that

    Log a = (formal part) + 2*mu*L,           L = pi*i.

mu is not computable, but a certified Arb enclosure of it is (mu = -floor((t+1)/2)
with t = Im(exponent)/pi known as a ball).  For the values in question |mu| is
astronomically large (> 10^(10^5)).

Unknowns enter in two ways:

 (1) as coefficients:  a value's key  (q0, q)  gets entries  q_{j,a} * mu_j  along
     generator B_a.  These are encoded in the exponent vector by pseudo-indices
     P(j, a) < 0, so  exp(q . B)  with a pseudo entry means  exp(q * mu_j * B_a).
 (2) inside monomials: a value with such a key, used as an exponent, multiplies the
     ring element by a monomial whose exponent vector contains pseudo entries.

Ring elements carrying a factor mu_j ("tagged parts") are reduced exactly against the
echelon (this is a specialisation, valid for every integer mu_j).  Monomials whose
exponent contains pseudo entries are treated as new coordinates; this is valid at the
true values of the mu_j because, as checked at the end with Arb enclosures, their
exponent vectors cannot coincide with any other exponent vector that occurs.
Likewise, two keys that differ formally can only be equal for special values of
the mu_j; every such possibility is excluded with the enclosures.
"""
from __future__ import annotations

import sys
import time
from fractions import Fraction as F

from flint import acb, arb, ctx

from schanuel_a198683 import (ZERO, Echelon, L_ELT, qvec_add, ring_add_into,
                              ring_mul_monomial, root_of_unity, to_coords)

BIG = 10 ** 7


def P(j, a):
    return -(1 + j * BIG + a)


def unP(code):
    c = -code - 1
    return c // BIG, c % BIG


def is_real_idx(x):
    return x >= 0


class NotHandled(Exception):
    pass


class PEngine:
    def __init__(self, prec):
        ctx.prec = prec
        self.prec = prec
        self.PI = arb.pi()
        self.L_num = acb(0, self.PI)
        self.gens, self.gen_num, self.gen_node = [], [], []
        self.ech = Echelon()
        self.ech.add(to_coords(L_ELT), {0: F(1)})
        self.mono_cache = {}
        self.mu = []            # list of dict(node=..., ball=arb)
        self.tmap = {}
        self.conj = []          # conj[j] = {atom: coef}: complex conjugate of B_j in atoms (0 = L)
        self.flags = []
        self.margins = []

    # ---- numerics (with Arb enclosures of the unknowns) ----
    def lin_num(self, qv):
        s = acb(0)
        for j, q in qv:
            qq = acb(arb(q.numerator) / q.denominator)
            if j >= 0:
                s += self.gen_num[j] * qq
            else:
                jm, a = unP(j)
                s += self.gen_num[a] * qq * self.mu[jm]["ball"]
        return s

    def mono_num(self, qv):
        r = self.mono_cache.get(qv)
        if r is None:
            r = self.lin_num(qv).exp()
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

    # ---- formal pieces ----
    def lin_pelt(self, qv, q0):
        """Tagged ring element  q0*L + sum q_j B_j + sum q mu_j B_a  (tag None = untagged)."""
        pe = {None: {}}
        ring_add_into(pe[None], {(1, ()): (q0, ZERO)})
        for j, q in qv:
            if j >= 0:
                ring_add_into(pe[None], self.gens[j], (q, ZERO))
            else:
                jm, a = unP(j)
                ring_add_into(pe.setdefault(jm, {}), self.gens[a], (q, ZERO))
        return pe

    def classify(self, pe, node):
        """Key (q0 mod 2, qv) of exp(pe), pe = {tag: ring element}."""
        extra = {}
        for tag, Ej in pe.items():
            if tag is None or not Ej:
                continue
            vec, combo = self.ech.reduce(to_coords(Ej), {})
            if vec:
                raise NotHandled(f"tagged part mu_{tag} not in span at node {node}")
            for a, x in combo.items():
                c = -x
                if c == 0:
                    continue
                if a == 0:
                    if (c / 2).denominator != 1:
                        raise NotHandled(f"parity of mu_{tag} needed at node {node} (c={c})")
                    continue
                code = P(tag, a - 1)
                extra[code] = extra.get(code, ZERO) + c
        E0 = pe.get(None, {})
        vec, combo = self.ech.reduce(to_coords(E0), {})
        new = False
        if not vec:
            q0 = -combo.get(0, ZERO)
            qd = {a - 1: -x for a, x in combo.items() if a != 0 and x != 0}
        else:
            j = self.new_gen(E0, vec, combo, node)
            q0, qd, new = ZERO, {j: F(1)}, True
        for code, x in extra.items():
            qd[code] = qd.get(code, ZERO) + x
        qv = tuple(sorted((j, q) for j, q in qd.items() if q != 0))
        return (q0 % 2, qv), new

    def new_gen(self, E0, vec, combo, node):
        """Add generator B_j = E0 and, if independent, its complex conjugate."""
        j = len(self.gens)
        self.gens.append(E0)
        self.gen_num.append(self.ring_num(E0))
        self.gen_node.append(node)
        self.conj.append(None)
        combo = dict(combo)
        combo[j + 1] = F(1)
        self.ech.add(vec, combo)
        C = self.conj_ring(E0)
        cvec, ccombo = self.ech.reduce(to_coords(C), {})
        if not cvec:
            self.conj[j] = {a: -x for a, x in ccombo.items() if x != 0}
        else:
            j2 = len(self.gens)
            self.gens.append(C)
            self.gen_num.append(self.gen_num[j].conjugate())
            self.gen_node.append(("conj", node))
            self.conj.append({j + 1: F(1)})
            self.conj[j] = {j2 + 1: F(1)}
            ccombo[j2 + 1] = F(1)
            self.ech.add(cvec, ccombo)
        return j

    def conj_qv(self, qv):
        """conjugate of the exponent q.B: returns (L-coefficient, new qv)."""
        cL = ZERO
        d = {}
        for j, q in qv:
            if j >= 0:
                for a, c in self.conj[j].items():
                    if a == 0:
                        cL += q * c
                    else:
                        d[a - 1] = d.get(a - 1, ZERO) + q * c
            else:
                jm, b = unP(j)
                for a, c in self.conj[b].items():
                    if a == 0:
                        if (q * c / 2).denominator != 1:
                            raise NotHandled("conjugate of an unknown multiple of L")
                    else:
                        code = P(jm, a - 1)
                        d[code] = d.get(code, ZERO) + q * c
        return cL, tuple(sorted((x, q) for x, q in d.items() if q != 0))

    def conj_ring(self, elt):
        out = {}
        for (a, qv), c in elt.items():
            cL, qv2 = self.conj_qv(qv)
            z = root_of_unity(cL)
            cc = (c[0], -c[1])
            if a % 2:
                cc = (-cc[0], -cc[1])
            cc = (cc[0] * z[0] - cc[1] * z[1], cc[0] * z[1] + cc[1] * z[0])
            m = (a, qv2)
            v = out.get(m, (ZERO, ZERO))
            v = (v[0] + cc[0], v[1] + cc[1])
            if v[0] == 0 and v[1] == 0:
                out.pop(m, None)
            else:
                out[m] = v
        return out

    def tsig(self, qv, q0):
        """t = Im(q0*L + q.B)/pi written as const + W/(2L), W = lin - conj(lin) in atoms.
        Returns (signature dict over (tag, atom) with atom != 0 for tag None, const)."""
        W = {}
        def add(k, x):
            W[k] = W.get(k, ZERO) + x
        for j, q in qv:
            if j >= 0:
                add((None, j + 1), q)
                for a, c in self.conj[j].items():
                    add((None, a), -q * c)
            else:
                jm, b = unP(j)
                add((jm, b + 1), q)
                for a, c in self.conj[b].items():
                    add((jm, a), -q * c)
        const = q0 + W.pop((None, 0), ZERO) / 2
        sig = tuple(sorted(((k, x) for k, x in W.items() if x != 0), key=str))
        return sig, const

    def sig_nonzero(self, sig):
        """certify that W != 0 at the true unknowns along some atom != L."""
        per = {}
        for (tag, a), x in sig:
            if a == 0:
                continue
            v = arb(x.numerator) / x.denominator
            if tag is not None:
                v = v * self.mu[tag]["ball"]
            per[a] = per.get(a, arb(0)) + v
        return any(not v.contains(0) for v in per.values())

    def log_of(self, key, node):
        """Principal Log as tagged element; introduces an unknown if the branch is not certified."""
        q0, qv = key
        if not qv:
            t = q0 % 2
            if t > 1:
                t -= 2
            return {None: ({(1, ()): (t, ZERO)} if t != 0 else {})}, "exact"
        X = self.lin_num(qv)
        tb = X.imag / self.PI + arb(q0.numerator) / q0.denominator
        u = (tb + 1) / 2
        m = None
        if u.is_finite():
            try:
                m = int(u.floor().unique_fmpz())
            except Exception:
                m = None
        if m is not None and (u > m) and (u < m + 1):
            margin = 2 * min(float((u - m).lower()), float((m + 1 - u).lower()))
            self.margins.append((node, margin))
            return self.lin_pelt(qv, q0 - 2 * m), "certified"
        # Same unknown (up to sign and an even shift) as an earlier one?
        sig, const = self.tsig(qv, q0)
        neg = tuple(sorted(((k, -x) for k, x in sig), key=str))
        for sg, sgn in ((sig, 1), (neg, -1)):
            prev = self.tmap.get(sg)
            if prev is None:
                continue
            jm, cprev = prev
            if sgn == 1:
                d = const - cprev          # t = t_prev + d
                if (d / 2).denominator == 1:
                    # m = m_prev + d/2, mu = mu_prev - d/2
                    pe = self.lin_pelt(qv, q0 - d)
                    ring_add_into(pe.setdefault(jm, {}), {(1, ()): (F(2), ZERO)})
                    self.flags.append(("reused-unknown", node, jm, d))
                    return pe, "unknown"
            else:
                d = const + cprev          # t = -t_prev + d
                if (d / 2).denominator == 1 and self.sig_nonzero(sg):
                    # t_prev is not an odd integer, so m = d/2 - m_prev, mu = -mu_prev - d/2
                    pe = self.lin_pelt(qv, q0 - d)
                    ring_add_into(pe.setdefault(jm, {}), {(1, ()): (F(-2), ZERO)})
                    self.flags.append(("reused-unknown-negated", node, jm, d))
                    return pe, "unknown"
            raise NotHandled(f"unknown at {node} related to mu_{jm} by sign {sgn}, shift {d}")
        # unknown branch integer: mu = -m in [-(t+1)/2, -(t-1)/2]
        jm = len(self.mu)
        self.tmap[sig] = (jm, const)
        ball = -tb / 2 + arb(0, 0.5)
        self.mu.append(dict(node=node, ball=ball, t=tb))
        pe = self.lin_pelt(qv, q0)
        ring_add_into(pe.setdefault(jm, {}), {(1, ()): (F(2), ZERO)})
        self.flags.append(("unknown-branch", node, jm))
        return pe, "unknown"


def mul_pe(pe, zeta, qv):
    return {t: ring_mul_monomial(e, zeta, qv) for t, e in pe.items() if e}


def run(nmax, prec, verbose=True, log=print):
    eng = PEngine(prec)
    I_KEY = (F(1, 2), ())
    levels, reps, counts = {1: [I_KEY]}, {1: ["i"]}, {1: 1}
    logs = {}
    cands_by_level = {}
    t0 = time.time()
    for n in range(2, nmax + 1):
        seen, out, outrep, cands = {}, [], [], []
        for k in range(1, n):
            for ia, ka in enumerate(levels[k]):
                if ka not in logs:
                    logs[ka] = eng.log_of(ka, (k, ia))
                la, status = logs[ka]
                for ib, kb in enumerate(levels[n - k]):
                    zeta = root_of_unity(kb[0])
                    E = mul_pe(la, zeta, kb[1])
                    node = (n, len(cands))
                    key, new = eng.classify(E, node)
                    cands.append((k, ia, ib, key, new))
                    if key not in seen:
                        seen[key] = len(out)
                        out.append(key)
                        outrep.append(f"({reps[k][ia]}^{reps[n-k][ib]})")
        levels[n], reps[n], counts[n] = out, outrep, len(out)
        cands_by_level[n] = cands
        npar = sum(1 for k in out if any(j < 0 for j, _ in k[1]))
        if verbose:
            log(f"n={n}: candidates={len(cands)} distinct={len(out)} gens={len(eng.gens)} "
                f"unknowns={len(eng.mu)} keys-with-unknowns={npar} t={time.time()-t0:.1f}s")
    return eng, levels, reps, counts, cands_by_level, logs


# ---------------------------------------------------------------------------
# Certification that the generic (formal) answer is the true one.
# ---------------------------------------------------------------------------

def mu_part(eng, qv, minus=()):
    """dict atom -> arb: sum of q*mu_j along atom a over the pseudo entries of qv minus those
    of `minus`; identical terms cancel exactly before the enclosures are used."""
    ex = {}
    for j, q in qv:
        if j < 0:
            ex[j] = ex.get(j, ZERO) + q
    for j, q in minus:
        if j < 0:
            ex[j] = ex.get(j, ZERO) - q
    d = {}
    for j, q in ex.items():
        if q != 0:
            jm, a = unP(j)
            d[a] = d.get(a, arb(0)) + eng.mu[jm]["ball"] * (arb(q.numerator) / q.denominator)
    return d


def certify_keys(eng, keys, unresolved=None):
    """Every pair of formally distinct keys, one with unknowns, is distinct at the true mu."""
    par = [k for k in keys if any(j < 0 for j, _ in k[1])]
    checked = 0
    # index of the plain keys by their projection away from a set S of atoms
    proj_index = {}
    def candidates_for(K, SK):
        S = frozenset(SK)
        if S not in proj_index:
            idx = {}
            for K2 in keys:
                if any(j < 0 for j, _ in K2[1]):
                    continue
                p = (K2[0], tuple((j, q) for j, q in K2[1] if j not in S))
                idx.setdefault(p, []).append(K2)
            proj_index[S] = idx
        p = (K[0], tuple((j, q) for j, q in K[1] if j >= 0 and j not in S))
        return proj_index[S].get(p, []) + [k for k in par if k != K]
    for K in par:
        q0K, qvK = K
        SK = {unP(j)[1] for j, _ in qvK if j < 0}
        realK = {j: q for j, q in qvK if j >= 0}
        for K2 in candidates_for(K, SK):
            if K2 == K or K2[0] != q0K:
                continue
            S = set(SK) | {unP(j)[1] for j, _ in K2[1] if j < 0}
            real2 = {j: q for j, q in K2[1] if j >= 0}
            if {j: q for j, q in realK.items() if j not in S} != {j: q for j, q in real2.items() if j not in S}:
                continue
            # possible only if, for every atom a in S, the coefficients agree at the true mu
            mK = mu_part(eng, qvK, K2[1])
            separated = False
            for a in S:
                diff = (mK.get(a, arb(0))
                        + arb(realK.get(a, ZERO).numerator) / realK.get(a, ZERO).denominator
                        - arb(real2.get(a, ZERO).numerator) / real2.get(a, ZERO).denominator)
                if not diff.contains(0):
                    separated = True
                    break
            checked += 1
            if not separated:
                if unresolved is None:
                    raise RuntimeError(f"cannot exclude coincidence of {K} and {K2}")
                unresolved.append((K, K2))
    return len(par), checked


def certify_monomials(eng, unresolved=None):
    """Exponent vectors containing unknowns differ, at the true mu, from all other exponent vectors."""
    monos = set()
    for g in eng.gens:
        for (a, qv) in g:
            monos.add(qv)
    for piv, (vec, _) in eng.ech.rows.items():
        for (m, part) in vec:
            monos.add(m[1])
    par = [m for m in monos if any(j < 0 for j, _ in m)]
    M = max((abs(q) for m in monos for j, q in m if j >= 0), default=ZERO)
    bound = arb(2 * M.numerator) / M.denominator + 1
    unres = []
    for m in par:
        mp = mu_part(eng, m)
        # distinct from every vector without unknowns if some mu-coordinate exceeds 2M
        big = any((x > bound) or (x < -bound) for x in mp.values())
        if not big:
            if unresolved is None:
                raise RuntimeError(f"cannot separate monomial {m}")
            unres.append(("mono-vs-plain", m))
        for m2 in par:
            if m2 == m:
                continue
            md = mu_part(eng, m, m2)
            r1 = {j: q for j, q in m if j >= 0}
            r2 = {j: q for j, q in m2 if j >= 0}
            ok = False
            for a in set(md) | set(r1) | set(r2):
                d = (md.get(a, arb(0))
                     + arb(r1.get(a, ZERO).numerator) / r1.get(a, ZERO).denominator
                     - arb(r2.get(a, ZERO).numerator) / r2.get(a, ZERO).denominator)
                if not d.contains(0):
                    ok = True
                    break
            if not ok:
                if unresolved is None:
                    raise RuntimeError(f"cannot separate monomials {m} and {m2}")
                unres.append(("mono-vs-mono", m, m2))
    if unresolved is not None:
        unresolved.extend(unres)
    return len(par), len(monos)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--nmax", type=int, default=14)
    ap.add_argument("--prec", type=int, default=800)
    a = ap.parse_args()
    sys.set_int_max_str_digits(0)
    eng, levels, reps, counts, cbl, logs = run(a.nmax, a.prec)
    for n in range(2, a.nmax + 1):
        np_, ch = certify_keys(eng, levels[n])
        print(f"n={n}: keys with unknowns={np_}, near-coincidences checked={ch}", flush=True)
    print("monomials with unknowns / all:", certify_monomials(eng))
    print("unknowns:", [(u["node"], u["ball"].mid().str(5, radius=False)) for u in eng.mu])
    print("counts:", [counts[n] for n in range(1, a.nmax + 1)])


def infinite_unknowns(eng, items):
    """unknown indices occurring in the given keys/monomials whose enclosure is not finite."""
    out = set()
    for it in items:
        for j, _ in it:
            if j < 0:
                jm = unP(j)[0]
                if not eng.mu[jm]["ball"].is_finite():
                    out.add(jm)
    return out
