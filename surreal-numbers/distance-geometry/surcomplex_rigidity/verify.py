"""Exact checks for Automatic rigidity in the surcomplex plane.
Python 3.10+ and SymPy. Run without -O. The finite step, row and
inversor checks adapt the tests of the preceding manuscript.
"""
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement as multisets, product, permutations
from sympy import I, Rational, expand, conjugate, sqrt, simplify
if not __debug__:
    raise RuntimeError("Run without -O.")


def check_steps():
    # Letters record (ratio index, exponent of z, angle in twelfths
    # of a turn modulo 12, radial exponent). Index -1 is reserved for E.
    letters = [(-1, 0, 2*e, 0) for e in (-1,1)]
    for j in range(4):
        for e in (-1, 1):
            letters.append((j, 2*e, 0, 0))
            for radial in (-1,1):
                letters.append((j, -e, 3*e, radial))
    triples = 0
    for word in multisets(letters,3):
        triples+=1
        assert (sum(s[2] for s in word) % 12
                or any(sum(a for k,a,_,_ in word if k == j) for j in range(4)))
    print(f"Three steps: {triples} multisets, none angularly balanced.")
    count = phase = possible = 0
    for word in multisets(letters,4):
        count += 1
        if sum(s[2] for s in word) % 12:
            continue
        if any(sum(a for k,a,_,_ in word if k == j) for j in range(4)):
            continue
        phase += 1
        radial = [sum(e for k,_,_,e in word if k == j) for j in range(4)]
        left = [v for v in radial if v]
        if left:
            # A single power cannot be 1. Two unequal ratios cannot
            # have equal nonzero powers of the same positive order.
            assert len(left) == 1 or (len(left) == 2 and
                                      abs(left[0]) == abs(left[1]))
            continue
        possible += 1
        def inverse(step):
            k,a,t,e = step
            return k,-a,-t,-e
        assert Counter(word) == Counter(map(inverse,word))
        for v in set(permutations(word)):
            if all(inverse(v[i]) != v[(i+1)%4] for i in range(4)):
                assert inverse(v[0]) == v[2] and inverse(v[1]) == v[3]
    print(f"Four steps: {count} multisets, {phase} balanced in angle, "
          f"{possible} also balanced in radius; all pair.")


def norm2(a):
    return expand(a*conjugate(a))


def check_link_arrays():
    r = Rational(50,313)
    assert r < Rational(1,6)
    z = (312 + 25*I)/313
    assert norm2(z) == 1 and expand(z-conjugate(z)) == I*r
    h, v = z*z, I*conjugate(z)
    e = (1+I*sqrt(3))/2
    assert expand(v*v*h) == -1
    diag=0
    for S, path in [(r, (1,r*v,v*v,-1)), (1/r, (1,v/r,v*h/r,-1))]:
        lengths2 = {1,S*S}
        X = [[expand(e**j * w) for w in path] for j in range(4)]
        assert X[0][0] == X[3][3] == 1
        assert X[0][3] == X[3][0] == -1
        for j,k in product(range(4),repeat=2):
            assert norm2(X[j][k]) in lengths2
            if j<3:
                assert norm2(X[j+1][k]-X[j][k]) in lengths2
            if k<3:
                assert norm2(X[j][k+1]-X[j][k]) in lengths2
            if j<3 and k<3:
                a,b,c,d = X[j][k], X[j+1][k], X[j+1][k+1], X[j][k+1]
                assert len({a,b,c,d}) == 4
                assert expand(a*c-b*d) == 0
                for diff in [a-c,b-d]:
                    assert 4*norm2(diff) >= min(lengths2)
                    diag+=1
    print(f"Spindle length condition passed at {diag} diagonals.")
    print("Antipode: 2 exact arrays, 18 simple cells, 48 side tests, "
          "32 radii and both corner swaps.")


def check_midpoints():
    # Five opposite-point constraints and four cross edges on two rows.
    # Four samples force equal cross increments by the four-sample lemma.
    from sympy import Matrix, symbols, linear_eq_to_matrix
    X = symbols('x:4')
    Y = symbols('y:4')
    Z = symbols('z')
    tests = []
    for row in (X,Y):
        for j in (0,1):
            tests.append(row[j]+row[j+2]-2*row[j+1])
    tests.append(X[2]+Z-2*Y[2])
    assert len(tests)==5 and 9+len(tests)*(16-4+9*6)==339
    tests += [Y[j]-X[j]-(Y[0]-X[0]) for j in range(1,4)]
    unknowns = (*X,*Y,Z)
    A,_ = linear_eq_to_matrix(tests,unknowns)
    B,_ = linear_eq_to_matrix(tests+[X[0]+Z-2*Y[1]],unknowns)
    assert A.rank()==B.rank()==6
    p,u,v = symbols('p u v')
    data = [p+j*u for j in range(4)]+[p+j*u+v for j in range(4)]+[p+2*u+2*v]
    assert (B*Matrix(data)).applyfunc(expand)==Matrix.zeros(9,1)
    print("Reduced midpoint: 5 opposite-point tests, 339 vertex bound, rank 6.")


def check_bounds():
    x=F(1,11)
    assert x-x**3/6 > F(1,12) and 5*x < F(3,6) and 8*x < F(3,2)
    coeff=max(F(abs(j-k)+abs(k-i),j-i)
              for i,j,k in product(range(4), repeat=3) if i<j)
    assert coeff == 5 and coeff/6 < 1
    a,b=F(3),F(7,4)
    assert (a-b)**2 < 2 and a+b >= 2
    assert min(a-b,b-a/6,a-b/6)>F(7,6)
    assert (a+b)/6<F(5,6)
    assert F(29,4)<F(11,4)**2 and 9-F(19,8)**2>1
    # Check both reconstruction directions of the inversion cell
    # with rational inputs in [-1,1]. Use d=(1,0) and Q=(5/2,w).
    for j in range(-8,9):
        Q = Rational(5,2)+I*Rational(j,8)
        P = expand(5*Q/norm2(Q))
        m = expand((P+Q)/2)
        H = sqrt((9-norm2(m))/norm2(Q))*I*Q
        B,C = expand(m+H),expand(m-H)
        assert norm2(P-1)==1 and norm2(P-Q)>=Rational(1,4)
        assert 4 < norm2(B-C) <= 16
        assert Rational(1,16) <= norm2(P-Q) <= Rational(17,4)**2
        for u in (B,C):
            assert simplify(norm2(u)) == 9
            assert simplify(norm2(u-P))==simplify(norm2(u-Q))==4
    print("Four samples, angle bounds, annulus constants and 17 inversion cells passed.")


def parts(labels,n):
    if len(labels)==n:
        yield labels
    else:
        for i in range(2+max(labels)):
            yield from parts(labels+(i,),n)


def pair(a,b):
    assert a!=b
    return tuple(sorted((a,b)))


def diamond(p,q,a,b):
    return {pair(a,b),pair(p,a),pair(p,b),pair(q,a),pair(q,b)}


def check_spindle():
    from itertools import combinations
    graph=diamond(0,1,2,3)|diamond(0,4,5,6)|{(1,4)}
    assert len(graph)==11
    total=valid=0
    for v in parts((0,),7):
        total+=1
        if any(v[a]==v[b] for a,b in graph):
            continue
        image={pair(v[a],v[b]) for a,b in graph}
        if any(all(e in image for e in combinations(t,2))
               for t in combinations(range(max(v)+1),4)):
            continue
        valid+=1
        assert v[0]!=v[1] and pair(v[0],v[1]) not in image
    assert total==877 and valid>0
    print(f"Spindle: {total} partitions, {valid} loopless K4-free quotients (by partition); no tip folds.")


def generate_midpoint():
    # Vertex numbers 0,1,2 are the ordered terminals X0,Y1,Z.
    names=['X0','Y1','Z','X1','X2','X3','Y0','Y2','Y3']
    edges=set()
    def new(name):
        names.append(name)
        return len(names)-1
    def opposite(o,p,q):
        # Original middle vertices of a diamond: center and one intervening corner.
        tag=names[o]+'-'+names[p]+'-'+names[q]
        grid={(0,0):p,(0,3):q,(3,0):q,(3,3):p}
        for j,k in product(range(4), repeat=2):
            if (j,k) not in grid:
                grid[j,k]=new(f'{tag}-g{j}{k}')
            x=grid[j,k]
            edges.add(pair(x,o))
            if j: edges.add(pair(x,grid[j-1,k]))
            if k: edges.add(pair(x,grid[j,k-1]))
        for j,k in product(range(3), repeat=2):
            a,b,c,d=grid[j,k],grid[j+1,k],grid[j+1,k+1],grid[j,k+1]
            for u,v,m in [(a,c,b),(b,d,c)]:
                assert diamond(u,v,o,m)<=edges
                r,l,h=[new(f'{tag}-s{j}{k}-{u}-{i}') for i in range(3)]
                edges.update(diamond(u,r,l,h))
                edges.add(pair(v,r))
    X=[0,3,4,5]
    Y=[6,1,7,8]
    for row in X,Y:
        for j in (0,1):
            opposite(row[j+1],row[j],row[j+2])
    opposite(Y[2],X[2],2)
    edges.update(pair(a,b) for a,b in zip(X,Y))
    assert len(set(names))==len(names)==339
    assert set().union(*(set(e) for e in edges))==set(range(339))
    assert not {pair(0,1),pair(0,2),pair(1,2)}&edges
    path=Path(__file__).with_name("midpoint.edges")
    data=['# Automatic rigidity. Midpoint test. Undirected graph, zero based.',
          '# Ordered terminals 0 1 2. The middle terminal 1 must be the midpoint of 0 and 2.',
          f'# {len(names)} vertices, {len(edges)} edges. Only listed edges are required.']
    data.extend(f'# {i} {v}' for i,v in enumerate(names))
    data.extend(f'{i} {j}' for i,j in sorted(edges))
    path.write_text('\n'.join(data)+'\n',encoding='ascii')
    print(f"Generated midpoint.edges: {len(names)} vertices, {len(edges)} edges, terminals 0 1 2.")


def trace_check():
    # Quotient algebra Q[X]/f(X), possibly nonreduced.
    from sympy import Matrix, Poly, symbols, rem, sign
    x=symbols('x')
    def signature(M):
        # Real-rooted characteristic polynomial. Count sign changes at +/-X.
        p=M.charpoly().all_coeffs()
        def V(s):
            signs=[sign(c)*s**i for i,c in enumerate(p) if c]
            return sum(1 for a,b in zip(signs,signs[1:]) if a!=b)
        return V(1)-V(-1)
    ntests=0
    for a in [0,1,2]:
        # f = derivative of (x^2 - a)^2 + x^6/3, up to a scalar
        f=x**5+2*x**3-2*a*x
        roots=[0] if not a else [0,sqrt(sqrt(1+2*a)-1),-sqrt(sqrt(1+2*a)-1)]
        n=Poly(f,x).degree()
        def T(g):
            def tr(k):
                return sum(Poly(rem(g*x**(k+j),f,x),x).nth(j) for j in range(n))
            t=[tr(k) for k in range(2*n-1)]
            return Matrix(n,n,lambda i,j:t[i+j])
        for g in [x,x**2,1-x**2,-x**2,1,(x**2-a)**2+x**6/3-1]:
            h=Poly(g,x)
            exact=[sign(simplify(h.eval(v))) for v in roots]
            assert signature(T(g))==sum(exact)
            assert signature(T(g**2))+signature(T(g))==2*exact.count(1)
            ntests+=1
    print(f"Hermite traces: {ntests} weight systems, including multiple roots and zero weights.")


def grouped_signs():
    from random import Random
    rng=Random(20261212)
    def sgn(x):return (x>0)-(x<0)
    count=tied=cancel=0
    # Lexicographically ordered exponent pairs (a,b) represent a*omega+b.
    # Linear forms have each coefficient between 0 and 4.
    for _ in range(500):
        g=[(rng.randrange(-2,3),rng.randrange(-4,5)) for _ in range(3)]
        betas=[tuple(rng.randrange(5) for j in range(3)) for _ in range(24)]
        coefs=[rng.randrange(-8,9) for b in betas]
        betas.append(betas[0]); coefs.append(-coefs[0])
        def dot(b,x):return sum(u*v for u,v in zip(b,x))
        keys=[tuple(dot(b,x) for x in zip(*g)) for b in betas]
        k=[100*a+b for a,b in g]
        indices=[dot(b,k) for b in betas]
        assert all(sgn(x-y)==((u>v)-(u<v)) for (x,u),(y,v) in
                   zip(sorted(zip(indices,keys)),sorted(zip(indices,keys))[1:]))
        groups=Counter()
        for z,c in zip(keys,coefs):groups[z]+=c
        tied+=int(len(groups)<len(betas)-1)
        cancel+=int(any(c==0 for c in groups.values()))
        goal=next((sgn(groups[z]) for z in sorted(groups,reverse=True) if groups[z]),0)
        # Clear negative Laurent powers before evaluating at the finite base.
        T=sum(abs(c) for c in coefs)+2
        value=sum(c*T**(e-min(indices)) for e,c in zip(indices,coefs))
        assert sgn(value)==goal
        count+=1
    print(f"Grouped Laurent signs: {count} systems, {tied} with extra ties, {cancel} with canceled groups.")


def taylor_check():
    from sympy import symbols, diff, factorial
    # Work modulo t^6 in Q[x][t]. Here the prescribed tail (1+x^2)t
    # itself has a coefficient moved by the substitution.
    x,t=symbols("x t")
    N=6
    def trunc(a):
        a=expand(a)
        return sum(a.coeff(t,j)*t**j for j in range(N))
    def T(a):
        return trunc(sum(diff(a,x,j)*(1+x*x)**j*t**j/factorial(j) for j in range(N)))
    def inverse(a):
        b=a
        for j in range(N-1):
            b=expand(a+b-T(b))
        return b
    f=x**3+2*t*x-t**2*x**2+t**4
    g=1+x*t**2
    assert expand(T(f)-trunc(f.subs(x,x+(1+x*x)*t)))==0
    assert expand(T(f*g)-trunc(T(f)*T(g)))==0
    assert expand(inverse(T(f))-f)==expand(T(inverse(f))-f)==0
    print("Taylor substitution: multiplicativity and both inverse identities modulo t^6.")


if __name__=="__main__":
    check_steps()
    check_link_arrays()
    check_midpoints()
    check_bounds()
    check_spindle()
    generate_midpoint()
    trace_check()
    grouped_signs()
    taylor_check()
    print("All finite checks passed.")
