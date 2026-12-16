#!/usr/bin/env python3
"""
Supplementary checks for
  "Rigidity of monomial distances in surreal three-space".

Python 3.10+ with SymPy (tested with SymPy 1.14).  Run:  python3 verify.py
Leave assertions enabled.  Parts 2-4 use exact rational arithmetic only.

Part 1  numerical sanity check of the angle formulas (S), (K), (D) of Lemma 3.1
Part 2  exact Taylor coefficients of the cross-step functions at the regular tetrahedron
Part 3  Lemma 4.3 (equal cross angles, independent check) and the Groebner certificates
        of Lemma 4.8 (closed chains of four cross steps)
Part 4  the case list in the proof of Proposition 6.1 (images of far apexes)
Part 5  explicit instances of the four families of Theorem B, the three involutions of
        Lemma 3.2, the lattice of Proposition 9.1 and the identities behind Theorems C, D
"""
import itertools, math, sys, time
import sympy as sp

t_start = time.time()

# ----------------------------------------------------------------------------------------
# Part 1.  Angle formulas for the link of an edge ab, |ab| = 1.
# A point y adjacent to a and b has kind O, E, A or B and a parameter q in (0,1].
#   O : |ya| = |yb| = 1                 E : |ya| = |yb| = 1/q
#   A : |ya| = q, |yb| = 1              B : |ya| = 1, |yb| = q
# ----------------------------------------------------------------------------------------
def T(q): return q / math.sqrt(4 - q * q)
def C(q): return (2 - q * q) / (q * math.sqrt(4 - q * q))

def lengths(kind, q):
    return {'O': (1.0, 1.0), 'E': (1 / q, 1 / q), 'A': (q, 1.0), 'B': (1.0, q)}[kind]

def level(kind, q):
    return {'O': 1.0, 'E': 1 / q, 'A': q, 'B': q}[kind]

def coords(kind, q, phi):
    la, lb = lengths(kind, q)
    t = (la * la - lb * lb) / 2.0            # coordinate along the axis, origin at the midpoint
    rho = math.sqrt(la * la - (t + 0.5) ** 2)
    return (t, rho * math.cos(phi), rho * math.sin(phi))

def dist(P, Q): return math.sqrt(sum((u - v) ** 2 for u, v in zip(P, Q)))

def cos_angle(k1, q1, k2, q2, chord):
    """cosine of the dihedral angle at ab between the half planes through two points
    of the given types whose mutual distance is `chord`."""
    (t1, r1, _), (t2, r2, _) = coords(k1, q1, 0.0), coords(k2, q2, 0.0)
    return ((t1 - t2) ** 2 + r1 * r1 + r2 * r2 - chord * chord) / (2 * r1 * r2)

def forced_chord(k1, q1, k2, q2):
    (a1, b1), (a2, b2) = lengths(k1, q1), lengths(k2, q2)
    if abs(a1 - a2) > 1e-14: return max(a1, a2)
    return max(b1, b2)

checks1 = 0
for (k1, q1, k2, q2) in [('E', .3, 'A', .09), ('A', .3, 'B', .43), ('O', 1, 'A', .21), ('O', 1, 'E', .21),
                         ('O', 1, 'B', .21), ('E', .3, 'B', .05), ('E', .3, 'E', .049), ('A', .55, 'A', .13),
                         ('B', .55, 'B', .13), ('E', .9, 'E', .8)]:
    c = cos_angle(k1, q1, k2, q2, forced_chord(k1, q1, k2, q2))
    if k1 == k2:
        pred = T(min(q1, q2)) * C(max(q1, q2))          # formula (K)
    else:
        pred = T(q1) * T(q2)                            # formula (D)
    assert abs(c - pred) < 1e-12, (k1, q1, k2, q2, c, pred)
    checks1 += 1
for (k, q, chi) in [('E', .3, .2), ('A', .3, 1.0), ('O', 1, 1.0), ('O', 1, .3), ('B', .09, .5), ('E', .7, 1.0)]:
    c = cos_angle(k, q, k, q, chi * level(k, q))
    assert abs(c - (1 - 2 * chi * chi / (4 - q * q))) < 1e-12       # formula (S)
    checks1 += 1
assert abs(cos_angle('O', 1, 'O', 1, 1.0) - 1 / 3) < 1e-14
print(f"Part 1: {checks1} instances of the angle formulas (S), (K), (D) agree with coordinates")

# ----------------------------------------------------------------------------------------
# Part 2.  Taylor coefficients.  With q = exp(-p x) the defect delta = pi/2 - Delta of a
# cross step is  asin(T(q)T(q'))  (different kinds)  or  asin(T(q_<) C(q_>))  (same kind).
# We expand in x at x = 0, where every step tends to asin(1/3), and multiply by sqrt(2).
# ----------------------------------------------------------------------------------------
x, h = sp.symbols('x h')
a, b = sp.symbols('a b')
ORDER = 6

def Ts(s): return sp.exp(-s) / sp.sqrt(4 - sp.exp(-2 * s))
def Cs(s): return (2 - sp.exp(-2 * s)) / (sp.exp(-s) * sp.sqrt(4 - sp.exp(-2 * s)))

asin_series = sp.series(sp.asin(sp.Rational(1, 3) + h), h, 0, ORDER + 1).removeO()

def taylor(sin_delta):
    s = sp.series(sin_delta, x, 0, ORDER + 1).removeO()
    hh = sp.expand(s - sp.Rational(1, 3))
    assert hh.subs(x, 0) == 0
    total = 0
    for k in range(ORDER + 1):
        term = sp.expand(hh ** k)
        term = sum(term.coeff(x, i) * x ** i for i in range(ORDER + 1))
        total += asin_series.coeff(h, k) * term
    total = sp.expand(total)
    out = [sp.nsimplify(sp.simplify(total.coeff(x, i) * sp.sqrt(2))) for i in range(1, ORDER + 1)]
    for o in out:
        assert sp.Poly(o, a, b).domain == sp.QQ          # rational coefficients after scaling
    return out

coefD = taylor(Ts(a * x) * Ts(b * x))        # different kinds, exponents a, b
coefK = taylor(Ts(b * x) * Cs(a * x))        # same kind, exponents a < b
assert sp.expand(coefD[0] + sp.Rational(2, 3) * (a + b)) == 0
assert sp.expand(coefK[0] - sp.Rational(2, 3) * (2 * a - b)) == 0
assert sp.expand(coefD[1] - (13 * a**2 + 18 * a * b + 13 * b**2) / 18) == 0
assert sp.expand(coefK[1] - (4 * a**2 - 36 * a * b + 13 * b**2) / 18) == 0
print(f"Part 2: Taylor coefficients to order {ORDER} computed; first and second orders as in formula (8)")

# ----------------------------------------------------------------------------------------
# Part 3.  Groebner certificates.
# ----------------------------------------------------------------------------------------
P = sp.symbols('p0:4')
z = sp.symbols('z')

def unit_ideal(polys, gens):
    polys = [sp.expand(f) for f in polys]
    polys = [f for f in polys if f != 0]
    if not polys: return False
    return sp.groebner(polys, *gens, order='grevlex').exprs == [sp.Integer(1)]

def stepD(u, v): return [c.subs({a: u, b: v}, simultaneous=True) for c in coefD]
def stepK(lo, hi): return [c.subs({a: lo, b: hi}, simultaneous=True) for c in coefK]

# Lemma 4.3: two cross steps from a common type tau_0 to distinct types tau_1, tau_3 have equal
# angles only if both are D-steps and the parameters of tau_1, tau_3 agree.  Exponent of tau_0
# normalised to 1 (or to 0 when tau_0 = O).
p1, p3 = sp.symbols('p1 p3')
n44 = 0
for o1 in (0, 1):
    for o3 in (0, 1):                                    # K-K, all orientations
        A_ = stepK(1, p1) if o1 == 0 else stepK(p1, 1)
        B_ = stepK(1, p3) if o3 == 0 else stepK(p3, 1)
        assert unit_ideal([u - v for u, v in zip(A_, B_)] + [1 - z * p1 * p3 * (p1 - 1) * (p3 - 1) * (p1 - p3)], [p1, p3, z])
        n44 += 1
    A_ = stepK(1, p1) if o1 == 0 else stepK(p1, 1)        # K-D
    assert unit_ideal([u - v for u, v in zip(A_, stepD(1, p3))] + [1 - z * p1 * p3 * (p1 - 1)], [p1, p3, z])
    assert unit_ideal([u - v for u, v in zip(A_, stepD(1, 0))] + [1 - z * p1 * (p1 - 1)], [p1, z])
    n44 += 2
for base in (0, 1):                                      # D-D
    assert unit_ideal([u - v for u, v in zip(stepD(base, p1), stepD(base, p3))] + [1 - z * (p1 - p3)], [p1, p3, z])
    n44 += 1
print(f"Part 3a: Lemma 4.3, {n44} certificates")

# Lemma 4.8: four cross steps.  Kinds up to permutations of E, A, B and dihedral symmetry.
def canon(kinds):
    best = None
    for perm in itertools.permutations('EAB'):
        m = dict(zip('EAB', perm)); m['O'] = 'O'
        k = [m[c] for c in kinds]
        for r in range(4):
            for refl in (False, True):
                kk = k[r:] + k[:r]
                if refl: kk = kk[::-1]
                s = ''.join(kk)
                if best is None or s < best: best = s
    return best

patterns = sorted(set(canon(k) for k in itertools.product('OEAB', repeat=4) if k.count('O') <= 1))
assert patterns == ['AAAA', 'AAAB', 'AAAO', 'AABB', 'AABE', 'AABO', 'ABAB', 'ABAE', 'ABAO', 'ABEO']
SIGNS = [(1, 1, -1, -1), (1, -1, -1, 1), (1, -1, 1, -1)]

def phis(kinds, eps, orient):
    out = [0] * ORDER
    for j in range(4):
        k = (j + 1) % 4
        pj = 0 if kinds[j] == 'O' else P[j]
        pk = 0 if kinds[k] == 'O' else P[k]
        if kinds[j] == kinds[k]:
            lo, hi = (pj, pk) if orient[j] == 0 else (pk, pj)
            cs = stepK(lo, hi)
        else:
            cs = stepD(pj, pk)
        for i in range(ORDER): out[i] += eps[j] * cs[i]
    return [sp.expand(o) for o in out]

chambers = 0
level2 = 0
families = {}
level3 = set()
for kinds in patterns:
    Ksteps = [j for j in range(4) if kinds[j] == kinds[(j + 1) % 4]]
    proper = [j for j in range(4) if kinds[j] != 'O']
    r = proper[-1]                                   # normalise this exponent to 1
    val = lambda j: 0 if kinds[j] == 'O' else (1 if j == r else P[j])
    gens = [P[j] for j in proper if j != r]
    for eps in SIGNS:
        for choice in itertools.product((0, 1), repeat=len(Ksteps)):
            orient = dict(zip(Ksteps, choice))
            ph = [f.subs(P[r], 1) for f in phis(kinds, eps, orient)]
            pos = sp.Integer(1)
            for j in proper:
                if j != r: pos *= P[j]
            for j in Ksteps: pos *= (val(j) - val((j + 1) % 4))
            # (i) every solution with nonzero exponents and distinct K-neighbours has
            #     p0 = p2 or p1 = p3
            assert unit_ideal(ph + [1 - z * pos * (val(0) - val(2)) * (val(1) - val(3))], gens + [z]), (kinds, eps, orient)
            chambers += 1
            # (ii) opposite vertices of different proper kinds with equal exponents
            for (i, k) in ((0, 2), (1, 3)):
                if kinds[i] == kinds[k] or 'O' in (kinds[i], kinds[k]): continue
                ii, kk = ((1, 3) if i == 0 else (0, 2))
                sub = {P[k]: val(i)} if k != r else {P[i]: 1}
                ph_sub = [sp.expand(f.subs(sub)) for f in ph]
                if all(f == 0 for f in ph_sub):
                    families.setdefault((kinds, 'mirror pair (%d,%d)' % (i, k)), []).append(eps)
                    continue
                other = val(ii) - val(kk)
                # otherwise the second pair must have equal exponents as well
                assert unit_ideal(ph + [val(i) - val(k), 1 - z * pos * other], gens + [z]), (kinds, eps, orient, i, k)
                level2 += 1
                if kinds[ii] != 'O' and kinds[kk] != 'O':
                    sub2 = {P[kk]: val(ii)} if kk != r else {P[ii]: 1}
                    ph2 = [sp.expand(f.subs(sub2)) for f in ph_sub]
                    if all(f == 0 for f in ph2):
                        families.setdefault((kinds, 'both pairs equal'), []).append((eps, choice))
                    elif kinds[ii] != kinds[kk]:
                        # (iii) both opposite pairs have different proper kinds and equal
                        #       exponents, and the coefficients do not vanish identically:
                        #       then there is no solution at all
                        pos2 = sp.expand(pos.subs(sub).subs(sub2))
                        gens2 = [g for g in gens if g not in sub and g not in sub2]
                        assert unit_ideal(ph2 + [1 - z * pos2], gens2 + [z]), (kinds, eps, orient)
                        level3.add((kinds, eps, choice))
print(f"Part 3b: Lemma 4.8, step (i): {chambers} chambers certified; step (ii): {level2} certificates;")
print("         identically vanishing families:")
for key in sorted(families): print("      ", key, sorted(set(families[key])))
print(f"         step (iii): {len(level3)} chambers certified, sequences {sorted(set(k for k, _, _ in level3))}")
# Expected: mirror pairs only in the patterns ABAE, ABEO without same-kind steps; "both pairs
# equal" only for AABB (family C') and for AAAB, ABAE with two coinciding opposite types
# (these are not chains with four distinct types).  In the paper X, Y, Z stand for A, B, E.
assert set(k for k, _ in families) == {'AAAB', 'AABB', 'ABAE', 'ABEO'}
assert all(lab == 'both pairs equal' for (k, lab) in families if k in ('AAAB', 'AABB'))
assert all(lab.startswith('mirror') or lab == 'both pairs equal' for (k, lab) in families if k in ('ABAE', 'ABEO'))

# Example 4.9: sequence (X,X,Y,Y), signs (+,+,-,-), chamber p0<p1, p2<p3.
t_ = sp.symbols('t')
ex = phis('AABB', (1, 1, -1, -1), {0: 0, 2: 0})
assert sp.expand(ex[0] - sp.Rational(2, 3) * (3 * (P[0] - P[2]) - 2 * (P[1] - P[3]))) == 0
sub_ex = {P[2]: P[0] - 2 * t_, P[3]: P[1] - 3 * t_}
assert sp.expand(ex[0].subs(sub_ex)) == 0
assert sp.expand(ex[1].subs(sub_ex) + t_ * (15 * P[0] - 8 * P[1] - 3 * t_) / 3) == 0
ex2 = phis('AABB', (1, -1, 1, -1), {0: 0, 2: 0})
assert sp.expand(ex2[0] - 2 * (P[0] + P[2])) == 0
print("         Example 4.9: Phi_1 and Phi_2 as stated")

# ----------------------------------------------------------------------------------------
# Part 4.  Proposition 6.1: where can the image b' of a far apex sit?
# Monomials are written omega^(-e); we record the exponent e (larger e = shorter length).
# Image triangle p'u'v' with |p'u'| = s (exponent 1) and |p'v'| = |u'v'| = D (exponent 0).
# For a pair (y,z) and an edge (c,b') we compute the types of y,z and test whether they are
# equal or have the same parameter and different kinds ("related").
# ----------------------------------------------------------------------------------------
t = sp.symbols('t', real=True)

def type_of(d_edge, la, lb):
    """type of a point with distances (exponents) la, lb to the ends of an edge of exponent d_edge;
    returns (kind, exponent of q) with exponent of q >= 0, or None if not ultrametric"""
    if sp.simplify(la - lb) == 0:
        return ('E' if sp.simplify(la - d_edge) != 0 else 'O', sp.simplify(d_edge - la))
    if sp.simplify(lb - d_edge) == 0: return ('A', sp.simplify(la - d_edge))
    if sp.simplify(la - d_edge) == 0: return ('B', sp.simplify(lb - d_edge))
    return None

def related(ty1, ty2):
    """list of conditions (sympy equations in t) under which the types are equal or related"""
    (k1, e1), (k2, e2) = ty1, ty2
    if k1 == 'O' or k2 == 'O':
        return [] if k1 != k2 else [sp.true]
    sol = sp.solve(sp.Eq(e1, e2), t)
    if sp.simplify(e1 - e2) == 0: return [sp.true]
    return sol

# positions of b' relative to the image triangle; exponents of |b'p'|, |b'u'|, |b'v'| as functions of t
positions = {
    'above the root (t<=0)':      ((t, t, t),            lambda v: v <= 0),
    'on the cluster {p,u} (0<t<=1)': ((t, t, 0),          lambda v: 0 < v <= 1),
    'near p (t>1)':               ((t, 1, 0),            lambda v: v > 1),
    'near u (t>1)':               ((1, t, 0),            lambda v: v > 1),
    'near v (t>0)':               ((0, 0, t),            lambda v: v > 0),
}
dist_exp = {('p', 'u'): 1, ('p', 'v'): 0, ('u', 'v'): 0}
def dd(x_, y_):
    return dist_exp[(x_, y_)] if (x_, y_) in dist_exp else dist_exp[(y_, x_)]

def allowed(pairs):
    """pairs: list of (y, z, c) meaning: y,z must have equal or related types with respect to (c', b')"""
    out = {}
    for name, ((bp, bu, bv), rng) in positions.items():
        bdist = {'p': bp, 'u': bu, 'v': bv}
        sols = None
        for (y_, z_, c_) in pairs:
            ty = type_of(bdist[c_], dd(y_, c_), bdist[y_])
            tz = type_of(bdist[c_], dd(z_, c_), bdist[z_])
            cond = related(ty, tz)
            cur = set()
            for c in cond:
                if c == sp.true: cur = None; break
                cur.add(sp.nsimplify(c))
            if cur is None: continue
            sols = cur if sols is None else (sols & cur)
        if sols is None:
            out[name] = 'all t'
        else:
            good = sorted(v for v in sols if rng(v))
            if good: out[name] = good
    return out

# equilateral source triangle: all three pairs are available
res_eq = allowed([('u', 'v', 'p'), ('p', 'v', 'u'), ('p', 'u', 'v')])
# general source triangle with apex p: only the pair (u,v) with respect to (p,b)
res_thin = allowed([('u', 'v', 'p')])
print("Part 4: admissible positions of b' (exponent t of the relevant distance, s <-> 1, D <-> 0)")
print("         equilateral source:", res_eq)
print("         general source    :", res_thin)
assert res_eq == {'on the cluster {p,u} (0<t<=1)': [sp.Rational(1, 2)], 'near v (t>0)': [1]}
assert res_thin == {'on the cluster {p,u} (0<t<=1)': [sp.Rational(1, 2)], 'near u (t>1)': [2], 'near v (t>0)': [1]}

# ----------------------------------------------------------------------------------------
# Part 5.  Explicit instances.
# ----------------------------------------------------------------------------------------
def mono(v, th, tol=1e-9):
    """is v a 'monomial' th^e with e in (1/4)Z ?"""
    e = math.log(v) / math.log(th)
    return abs(e * 4 - round(e * 4)) < tol

th = 0.37
def ang(k1, q1, k2, q2, chi=None):
    ch = chi * level(k1, q1) if chi is not None else forced_chord(k1, q1, k2, q2)
    return math.acos(cos_angle(k1, q1, k2, q2, ch))

def check_cycle(types, phis_):
    pts = [coords(k, q, f) for (k, q), f in zip(types, phis_)]
    for j in range(4):
        d = dist(pts[j], pts[(j + 1) % 4])
        assert mono(d, th), (j, d)
    assert dist(pts[0], pts[2]) > 1e-6 and dist(pts[1], pts[3]) > 1e-6
q, q2 = th, th ** 2
# (R) rhombus on the circle of type (E,q): chords th^(1/2)*level and th*level
al, be = ang('E', q, 'E', q, th ** .5), ang('E', q, 'E', q, th)
check_cycle([('E', q)] * 4, [0, al, al + be, be])
# (C) cell between (E,q) and (A,q)
dl = ang('E', q, 'A', q)
check_cycle([('E', q), ('E', q), ('A', q), ('A', q)], [0, al, al + dl, dl])
# (C') cell with a same-kind step
dk, dd_ = ang('E', q, 'E', q2), ang('E', q, 'A', q2)
check_cycle([('E', q), ('E', q2), ('A', q), ('A', q2)], [0, dk, dk + dd_, dd_])
# (M) mirror chain: mirror pair (A,q),(B,q); fixed points of kinds E and O
d1, d2 = ang('E', q2, 'A', q), ang('O', 1, 'A', q)
check_cycle([('E', q2), ('A', q), ('O', 1), ('B', q)], [0, d1, d1 - d2, d1])
check_cycle([('E', q2), ('A', q), ('E', q2), ('B', q)], [0, d1, 2 * d1, d1])
print("Part 5a: explicit chains of the four families (R), (C), (C'), (M) have monomial edges")

# inversion at a (radius 1) preserves the angular coordinate and exchanges E_q with A_q
for (k, qq, f) in [('E', .3, .7), ('B', .2, 1.1), ('O', 1, 2.0), ('A', .4, .3)]:
    Pt = coords(k, qq, f); A0 = (-0.5, 0.0, 0.0)
    v = [u - w for u, w in zip(Pt, A0)]; n2 = sum(c * c for c in v)
    Q = tuple(w + c / n2 for w, c in zip(A0, v))
    k2 = {'E': 'A', 'A': 'E', 'B': 'B', 'O': 'O'}[k]
    assert dist(Q, coords(k2, qq, f)) < 1e-12
print("Part 5b: the inversion at an endpoint permutes the kinds and keeps the angular coordinate")

# Proposition 9.1, face-centred cubic lattice: the linear map diag(al, al, ga) sends every nearest-neighbour
# vector (length sqrt 2) to a vector of length s or D, where al = s/sqrt2, ga^2 = D^2 - s^2/2
s0, D0 = sp.symbols('s0 D0', positive=True)
al_, ga_ = s0 / sp.sqrt(2), sp.sqrt(D0 ** 2 - s0 ** 2 / 2)
for vec in itertools.permutations((1, 1, 0)):
    for sg in itertools.product((1, -1), repeat=3):
        w = [vec[i] * sg[i] for i in range(3)]
        n2 = sp.simplify((al_ * w[0]) ** 2 + (al_ * w[1]) ** 2 + (ga_ * w[2]) ** 2)
        assert n2 in (s0 ** 2, D0 ** 2), n2
print("Part 5c: anisotropic images of the face-centred cubic lattice have edge lengths s and D only")

# Theorem C (Lemma 7.3): |p+z| = |p-z| forces p.z = 0 (polarisation)
pv = sp.symbols('a1:4'); zv = sp.symbols('b1:4')
dot = sum(u * w for u, w in zip(pv, zv))
assert sp.expand(sum((u + w) ** 2 for u, w in zip(pv, zv)) - sum((u - w) ** 2 for u, w in zip(pv, zv)) - 4 * dot) == 0
# Theorem D: the average of two ring embeddings is multiplicative only if they agree
s1, s2 = sp.symbols('s1 s2')
assert sp.factor((s1 ** 2 + s2 ** 2) / 2 - ((s1 + s2) / 2) ** 2) == (s1 - s2) ** 2 / 4
print("Part 5d: identities for Theorems C and D")
print(f"all checks passed in {time.time() - t_start:.1f} s")
