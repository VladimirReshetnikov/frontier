"""Supplementary rational checks and exhaustive graph tests. Python 3."""
from fractions import Fraction as F
from itertools import permutations, product

if not __debug__:
    raise RuntimeError("Enable assertions")

def cycle(s):
    return frozenset(zip(s, s[1:] + s[:1]))

def graph_checks():
    V = range(4)
    A = list(permutations(V, 2))
    cs = [cycle(s) for k in (3, 4) for s in permutations(V, k)
          if s[0] == min(s)]
    assert len(cs) == 14
    counts = [0, 0, 0]
    for bits in range(4096):
        graph = {a for k, a in enumerate(A) if bits & (1 << k)}
        present = [c for c in cs if c <= graph]
        if all((i,j) in graph or (j,i) in graph for i,j in A):
            counts[0] += 1
            if not any(len(c) == 4 for c in present):
                counts[1] += 1
                assert any(not any(((mask >> i) & 1) and not ((mask >> j) & 1)
                                   for i, j in graph) for mask in range(1,15))
        if all(sum(j == v for i,j in graph) >= 2 for v in V):
            counts[2] += 1
            assert any(c.isdisjoint(d) for c,d in product(present, repeat=2))
    # All 3^4 reduced graphs and the six isomorphism classes in the proof
    sets = set()
    for f in product(V,repeat=4):
        if all(i != f[i] for i in V):
            sets.add(min(tuple(t[f[t.index(i)]] for i in V) for t in permutations(V)))
    assert len(sets) == 6
    table = [('1230','012','023'),('1200','013','123'),('1032','0213','0312'),
             ('1000','123','132'),('1001','032','123'),('1002','132','0312')]
    for fm,cm,dm in table:
        f = tuple(map(int,fm))
        sets.remove(min(tuple(t[f[t.index(i)]] for i in V) for t in permutations(V)))
        omitted = {(f[i],i) for i in V}
        c,d = cycle(tuple(map(int,cm))),cycle(tuple(map(int,dm)))
        assert c.isdisjoint(d) and omitted.isdisjoint(c | d)
    assert not sets
    print("Graphs 4096, semicomplete %d, without four-cycle %d, indegree >=2 %d" % tuple(counts))

def interval_cuberoot(x, scale=10**13):
    lo,hi = 0, 1
    while F(hi,scale)**3 <= x:
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if F(mid, scale)**3 <= x:
            lo = mid
        else:
            hi = mid
    return F(lo,scale), F(hi,scale)

def cuts():
    w = F(207,500)
    x = 3*w
    g = F(5,2)-2*x
    assert g == F(2,125)
    r4 = 3*interval_cuberoot(51)[0]-11
    assert r4 > F(1,8) and r4*w/3 > g
    assert w-5*w*w/3 == F('0.12834') > g
    low,high = interval_cuberoot(2-x)
    H = 4*x+6*w*w-F(5,2)
    assert x/2+3-3*low < F('0.886')
    assert 4*(x/2+3-3*high) > H
    for i,(lhs,rhs) in enumerate(zip(['.838376','1.724376','2.610376'],
                                     ['.685584','1.499508','2.441772']),1):
        assert H-(4-i)*F('.886') == F(lhs) > F(rhs)
        assert i*(i-1)//2*(w+w*w)+i*(4-i)*w*w*F(4,3) == F(rhs)
    print("Three cut sizes checked")

def equal(scale):
    def root(x):
        return interval_cuberoot(x, scale)[0]
    def c(t):
        assert 0 <= t < 2
        return 3*root(2-t)-3+t/2
    def price(u,b,k):
        v = 1+u
        lo,hi = interval_cuberoot(v**3+1 if k==3 else u*(v**2+1),scale)
        offset = 3*v if k==3 else 3*u+2
        r = 3*lo-offset
        assert 0 < r < 3*hi-offset < F(1,2) < k*b
        return r/(1-r/(k*b))
    def E(u,b):
        return max(4*price(u,b,3),3*price(u,b,4))
    L = F(313,125)
    for w in [F(13,48),F('.398')]:
        assert 6*w*w+4*c(3*w)-L > F('.002')
    for line in ['.398 .4045 1.848 .0003 .0002', '.4045 .4077 2.355 .0003 .0004',
                 '.4077 .4094 2.90 .0003 .0004', '.4094 .4102 3.30 .0004 .0003',
                 '.4102 .41055 3.55 .0002 .0002', '.41055 .4107 3.66 .0003 .0002',
                 '.4107 .4108 3.72 .0002 .0001']:
        a,b,u,e,lowest = map(F,line.split())
        assert a*(6+E(u,b)/u)-L > e
        for w,d in product([a,b],[F(0),b/u]):
            H = 12*w+6*w*w-L
            t = 9*w/(4*(1-d))
            assert t < F('1.2')
            A = H-3*(3*w-c(3*w))-(1-d)*(3*w-c(t))-3*w*(w+d)/4
            assert A > lowest
    u = F(5,3)
    for w in [F('.4108'), L/6]:
        g = L-6*w
        H = 12*w+6*w*w-L
        assert w*price(u,L/6,4)/u-g > F('.0004')
        assert w-11*w*w/5-g > F('.0003')
        for j,margin in enumerate(['.004','.037','.020'],1):
            diff = H-(4-j)*(3*w-c(3*w))-j*(j-1)*(w+w*w)/2-8*j*(4-j)*w*w/5
            assert diff > F(margin)
    assert 27/(3+L) == F(3375,688)
    print('Equal excesses, all endpoints checked at scale', scale)

def translated():
    gl,gu = interval_cuberoot(F(1,4))
    assert F('.629') < gl < gu < F('.630')
    def f(h,t,side):
        g = [gl,gu][side]
        r = interval_cuberoot(1+t/3)[side]
        return 3*(g*(1+3*r*r)-1)/h-3-3*t/2-t*t/6
    assert f(F(11,10),F(3,2),0)>0 and f(F(19,20),F(5,2),1)<0
    assert f(F(1),F('2.1696995'),1)<0
    for line in ['.985 2.2609563 5.289647', '1 2.1696993 5.222741',
                 '1.025 2.0227776 5.116490','1.05 1.8819500 5.016397',
                 '1.08 1.7204462 4.903806','1.1 1.6170275 4.832991']:
        h,t,U = map(F,line.split())
        assert f(h,t,0)>0 and 27/(h*h*(3+t))<U
    assert 3*(4*gl-1)*10/11-3>F('1.1')
    assert 3*(4*gl-1)-3>F('1.5')
    assert 4*gu*20/19-1<F(5,3)
    assert 2*(F(1,6)-F(9,125))>F(1,6)
    assert F(1,3)>F(164,625)
    print('Scaled reflection, all six rows and endpoint inequalities checked')

def matrix():
    # Every expression below is affine in g once the signs of the
    # penalty arguments are fixed. Check both rational endpoints.
    D, R, R0 = F(21,10), F(51,10), F(9,2)
    a,b = F(1752,889), F(24624,112903)
    z0 = F(127,216)
    assert 3+a*z0-b*z0*z0 == 3*F(7,6)**2
    assert a-2*b*z0 == 2*F(6,7)
    bounds = [(713,714),(-238,-237),(1012,1013),(763,764),(509,510)]
    signs = []
    for g in interval_cuberoot(F(1,4)):
        v = 3*(4*g-1)-3
        J = (R+R0)*v/D-3*(4*g-1)
        assert J > 0
        l, star = a*g-F(3,2), -F(1,2)
        terms = [(l,a*g,-b*g/2), (l,a*g,-(1+b*g)/4),
                 (l,a*g,0), ((l+star)/2,a*g/2,0), (star,0,0)]
        flags = []
        for (lin,grad,q),(low,high) in zip(terms,bounds):
            assert q <= 0
            change = J-D*(grad+(R+R0)*q)
            flags.append(change < 0)
            value = v+D*lin+D*D*q+(R-R0)/R*min(0,change)
            assert F(low,1000) < value < F(high,1000)
        signs.append(flags)
    assert signs[0] == signs[1] == [False, False, True, False, False]
    print("Identity matrix entries and penalties checked")
    s = F(733,1000)
    assert F(135,343) < s**3
    assert F(18,7)+F(45,49)/s > F('3.82') > R*s
    assert F(21904333210,2**32) >= R
    assert F(21904333210,2**32)**3 < 135
    print("Opposite contact heights and determinant cutoff checked")

def volumes():
    c, h = F(57,100), F(911,1000)
    d = 3*c-F(3,2)
    v = 3*((2*c)**3-8*d**3/6+2*(h-c)*(4*c*c-2*d*d))
    assert v == F(17215281,2500000)
    assert v-F(285669,50000) == F(2931831,2500000)
    assert F(27)/F(10997,2000) == F(54000,10997)
    assert F(27)/F(51,10) == F(90,17)
    assert F(300,61)-F(54000,10997) == F(5100,670817)
    assert F(16,3)-F(90,17) == F(2,51)
    print("Mixed volume loss and ratio comparisons checked")

if __name__ == '__main__':
    graph_checks()
    cuts()
    equal(10**7)
    equal(10**13)
    matrix()
    translated()
    volumes()
    print('PASS')
