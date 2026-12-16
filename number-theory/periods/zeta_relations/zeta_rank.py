#!/usr/bin/env python3
"""Small-instance implementation of the rank algorithm in zeta_relations.tex.
Python 3.10+ and SymPy. No numerical zeta values or Galois groups are used.
Run 'python zeta_rank.py example.json'. Each polynomial is given in descending
coefficient order. A product has an optional "pi" exponent and "terms", each
a triple of a field name, an integer argument and a signed integer exponent.
Results about periods assume the paper's stated inputs.
"""
import sys, json
from itertools import count, product
from math import isqrt
from sympy import Poly, symbols, resultant, Matrix, ZZ, nextprime

X, Y = symbols("X Y")


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def scale(a, t):
    return a[0]*t, a[1]*t


def dist2(a, b):
    return (a[0]-b[0])**2 + (a[1]-b[1])**2


def scaled_eval(p, z, D):
    """Return D^deg(p) p(z/D) as a pair of integers."""
    a, b, k = 0, 0, 1
    for c in p.all_coeffs():
        a, b = a*z[0] - b*z[1] + int(c)*k, a*z[1] + b*z[0]
        k *= D
    return a, b


def root_data(p, digits):
    """Certify one root within R/D of each rational centre z/D."""
    D, R = 10**digits, 10**(digits - digits//(2*p.degree()))
    approx = p.nroots(n=digits+8, maxsteps=500)
    z = [tuple(int(round(t*D)) for t in w.as_real_imag()) for w in approx]
    for j, a in enumerate(z):
        # The factorization into linear factors proves the disk contains a root.
        if sum(v*v for v in scaled_eval(p, a, D)) >= R**(2*p.degree()):
            raise ArithmeticError('insufficient residual accuracy')
        if any(dist2(a, b) <= (5*R)**2 for b in z[:j]):
            raise ArithmeticError('root disks not separated')
    c = []
    for a in z:
        near = [j for j, b in enumerate(z)
                if dist2((a[0], -a[1]), b) <= (2*R)**2]
        if len(near) != 1:
            raise ArithmeticError('ambiguous conjugation')
        c.append(near[0])
    return z, R, c


def orbit_factors(p, q):
    """Separate ordered pairs by alpha + t beta."""
    for t in count(1):
        r = Poly(resultant(q.as_expr().subs(X,Y),
                           p.as_expr().subs(X,X-t*Y), Y), X, domain=ZZ)
        if r.is_sqf:
            return t, [h for h, _ in r.factor_list()[1]]


def can_vanish(h, z, D, R):
    """Exclude a factor if |h(z/D)| exceeds a derivative bound times R/D."""
    d = h.degree()
    B = max(D, abs(z[0])+abs(z[1])+R)
    # D^(d-1) sup |h'| on the disk is at most this integer.
    M = sum(abs(int(a))*(d-i)*B**(d-i-1)*D**i
            for i, a in enumerate(h.all_coeffs()[:-1]))
    return sum(v*v for v in scaled_eval(h,z,D)) <= (R*M)**2


def components(n, edges):
    p = list(range(n))
    def find(i):
        while i != p[i]:
            p[i] = p[p[i]]
            i = p[i]
        return i
    for u,v in edges:
        p[find(u)] = find(v)
    return [find(i) for i in range(n)]


def quotients(orbit, c):
    n = len(c)
    selected = {orbit[i,c[i]] for i in range(n)}
    adj = [[j for j in range(n) if orbit[i,j] in selected] for i in range(n)]
    T = components(n, ((i,j) for i in range(n) for j in adj[i]))
    C = components(n, ((u,v) for row in adj for u in row for v in row))
    return list(range(n)), T, C


def projected_count(orbit, a, b):
    """Connected components of the incidence graph of orbits and quotient pairs."""
    first, edges = {}, []
    for (i,j), k in orbit.items():
        key = a[i], b[j]
        edges.append((k,first.setdefault(key,k)))
    return len(set(components(len(set(orbit.values())),edges)))


class Rank:
    def __init__(self, fields):
        self.names = list(fields)
        self.ps = [Poly.from_list(v, gens=X, domain=ZZ) for v in fields.values()]
        if not all(p.degree()>=1 and p.LC()==1 and p.is_irreducible for p in self.ps):
            raise ValueError("Use monic irreducible integer polynomials")
        self.disc = [abs(int(p.discriminant())) for p in self.ps]
        self.factors = {}
        # nroots is only a candidate generator. Fail closed on unsuccessful inputs.
        for digits in (80,160,320,640,1280):
            try:
                self.build(digits)
                break
            except ArithmeticError:
                if digits == 1280:
                    raise

    def build(self, digits):
        n = len(self.ps)
        D = 10**digits
        roots = [root_data(p,digits) for p in self.ps]
        self.r2 = [sum(i!=j for i,j in enumerate(c))//2 for _,_,c in roots]
        self.orbits = {}
        for i, (a,R,_) in enumerate(roots):
            for j in range(i,n):
                b,S,_ = roots[j]
                if (i,j) not in self.factors:
                    self.factors[i,j] = orbit_factors(self.ps[i],self.ps[j])
                t, hs = self.factors[i,j]
                orbit = {}
                for u,v in product(range(len(a)),range(len(b))):
                    z = add(a[u],scale(b[v],t))
                    hits = [k for k,h in enumerate(hs) if can_vanish(h,z,D,R+t*S)]
                    if len(hits)!=1:
                        raise ArithmeticError('ambiguous orbital')
                    orbit[u,v] = hits[0]
                if any(list(orbit.values()).count(k) != h.degree()
                       for k,h in enumerate(hs)):
                    raise ArithmeticError('factor count mismatch')
                self.orbits[i,j] = orbit
        self.parts = [quotients(self.orbits[i,i],roots[i][2]) for i in range(n)]
        self.counts = {}
        for (i,j), orb in self.orbits.items():
            self.counts[i,j] = self.counts[j,i] = tuple(
                projected_count(orb,a,b) for a,b in zip(self.parts[i],self.parts[j]))

    def label(self, obj):
        e, sq, entries = obj.get("pi",0), 1, {}
        for name,s,m in obj.get("terms",[]):
            i = self.names.index(name)
            if type(s) != int or type(m) != int or type(e) != int:
                raise ValueError('integer arguments and exponents required')
            n = s if s >= 1 else 1-s
            r, d = self.r2[i], self.ps[i].degree()
            k = d-r if n%2 else r
            e += m*(n*(d-k) if s>=1 else (1-n)*k)
            if s>=1 and m%2:
                sq *= self.disc[i]
            entries[n,i] = entries.get((n,i),0)+m
        return e,sq,entries

    def gram(self, x, y, mod_pi=False):
        total = 0 if mod_pi else x[0]*y[0]
        for (n,i),m in x[2].items():
            for (k,j),b in y[2].items():
                if k==n:
                    P,T,C = self.counts[i,j]
                    total += m*b*((P-C+T-int(n==1)) if n%2 else (P-T))
        return total

    def report(self, objects):
        items = [self.label(obj) for obj in objects]
        G = Matrix([[self.gram(x,y) for y in items] for x in items])
        B = Matrix([[self.gram(x,y,True) for y in items] for x in items])
        def reps(A, rational=False):
            keys = []
            for i,x in enumerate(items):
                for j in keys:
                    if A[i,i]+A[j,j] != 2*A[i,j]:
                        continue
                    h = x[1]*items[j][1]
                    if not rational or isqrt(h)**2==h:
                        break
                else:
                    keys.append(i)
            return keys
        return dict(trdeg_over_Qbar=G.rank(),trdeg_over_Qbar_pi=B.rank(),
                    linear_rank_Q=len(reps(G,True)),linear_rank_Qbar=len(reps(G)),
                    linear_rank_Qbar_pi=len(reps(B)),Q_basis_indices=reps(G,True),
                    pi_exponents=[x[0] for x in items],
                    gram=[[int(v) for v in row] for row in G.tolist()],
                    field_data={name:dict(r2=self.r2[i],degrees_P_T_C=[
                        len(set(p)) for p in self.parts[i]]) for i,name in enumerate(self.names)})


def base_change(fields):
    """Choose a common disjoint imaginary quadratic and produce defining polynomials."""
    ps = {k: Poly.from_list(v, gens=X, domain=ZZ) for k,v in fields.items()}
    if not all(f.degree()>=1 and f.LC()==1 and f.is_irreducible for f in ps.values()):
        raise ValueError("Use monic irreducible integer polynomials")
    disc = [int(f.discriminant()) for f in ps.values()]
    p = 3
    while any(d%p == 0 for d in disc):
        p = int(nextprime(p))
    out = {}
    for k,f in ps.items():
        # The sums of roots are distinct: a collision between opposite signs
        # would put sqrt(-p) in the original splitting field.
        g = Poly(resultant(Y**2+p,f.as_expr().subs(X,X-Y),Y),X,domain=ZZ)
        if g.degree()!=2*f.degree() or not g.is_irreducible:
            raise ArithmeticError("base change certification failed")
        out[k] = [int(z) for z in g.all_coeffs()]
    return p,out


if __name__ == '__main__':
    with open(sys.argv[1],encoding="utf-8") as f:
        data = json.load(f)
    if "--residues" in sys.argv[2:]:
        p,ff = base_change(data["fields"])
        rep = Rank(ff).report([{"terms":[[k,1,1]]} for k in ff])
        rep.update(quadratic_radicand=-p,composita=ff)
    else:
        rep = Rank(data["fields"]).report(data["products"])
    print(json.dumps(rep,indent=2))
