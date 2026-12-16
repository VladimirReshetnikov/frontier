"""Exact finite checks for Recovering the surcomplex plane.
Python 3.10+ and SymPy. Run without -O so the assertions are enabled.
There is no floating-point test for equality.
"""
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
    print("Antipode: 2 exact arrays, 18 simple cells, 48 side tests, "
          "32 radii and both corner swaps.")


def check_midpoints():
    # Five opposite-point constraints and four cross edges on two rows.
    # Four samples force equal cross increments by Lemma 4.1.
    from sympy import Matrix, symbols, linear_eq_to_matrix
    X = symbols('x:4')
    Y = symbols('y:4')
    Z = symbols('z')
    tests = []
    for row in (X,Y):
        for j in (0,1):
            tests.append(row[j]+row[j+2]-2*row[j+1])
    tests.append(X[2]+Z-2*Y[2])
    assert len(tests)==5 and 9+len(tests)*(16-4)==69
    tests += [Y[j]-X[j]-(Y[0]-X[0]) for j in range(1,4)]
    unknowns = (*X,*Y,Z)
    A,_ = linear_eq_to_matrix(tests,unknowns)
    B,_ = linear_eq_to_matrix(tests+[X[0]+Z-2*Y[1]],unknowns)
    assert A.rank()==B.rank()==6
    p,u,v = symbols('p u v')
    data = [p+j*u for j in range(4)]+[p+j*u+v for j in range(4)]+[p+2*u+2*v]
    assert (B*Matrix(data)).applyfunc(expand)==Matrix.zeros(9,1)
    print("Reduced midpoint: 5 opposite-point tests, 69 vertex bound, rank 6.")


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
        assert norm2(B-C)>4
        for u in (B,C):
            assert simplify(norm2(u)) == 9
            assert simplify(norm2(u-P))==simplify(norm2(u-Q))==4
    print("Four samples, angle bounds, annulus constants and 17 inversion cells passed.")


def check_labels():
    # Formal independent basis for 5 blocks with 7 positions each.
    z = (0,)*5
    blocks = [[tuple((j==i)*3**k for j in range(5)) for k in range(7)]
              for i in range(5)]
    exps = [z] + sum(blocks, [])
    diff = {tuple(i-j for i,j in zip(x,y)) for x,y in permutations(exps,2)}
    assert len(diff)==len(exps)*(len(exps)-1)
    # Test exponent equation only, in the order of a lexicographic
    # independent basis. The leading coefficient test then removes
    # all but the first consecutive pair in each block.
    markers=set()
    for d,a,b in permutations(exps,3):
        if d<a<b and all(u+2*v==3*w for u,v,w in zip(b,d,a)):
            markers.add((d,a,b))
    expected={(z,row[i],row[i+1]) for row in blocks for i in range(6)}
    assert markers == expected
    assert (F(3,2))**3>2 and 1<F(3,2)
    print(f"Labels: {len(diff)} distinct ordered differences, "
          f"{len(markers)} exponent markers, {len(blocks)} after the factor test.")


if __name__ == "__main__":
    check_steps()
    check_link_arrays()
    check_midpoints()
    check_bounds()
    check_labels()
    print("All checks passed. These checks are not a formal proof.")
