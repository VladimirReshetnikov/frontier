"""Reproducible, finite checks. Run with assertions enabled."""
from collections import Counter
from itertools import combinations, product
from random import Random
from branches import label_branches, link_branches, forest_structure, branches
from model import solve, brute, assignments, forest

R = Random(261212)


def inversion(seq):
    return (-1)**sum(a>b for a,b in combinations(seq,2))


def sign_of_ports(directed, block):
    # Each marked arc e has a tail token 2e and a head token 2e+1.
    col = list(range(2*len(directed)))
    row = sorted(col,key=lambda i:(directed[i//2][i%2],i%2))
    def cell(i):
        return directed[i//2][i%2]//block, (i//2)//block
    A = sorted(row,key=cell)
    B = sorted(col,key=lambda i:cell(i)[::-1])
    rpos = {x:i for i,x in enumerate(A)}
    cpos = {x:i for i,x in enumerate(B)}
    s = inversion([rpos[x] for x in row])*inversion([cpos[x] for x in col])
    counts = Counter(map(cell,col))
    for (i,j),(u,v) in combinations(counts,2):
        if (i-u)*(j-v)<0:
            s *= (-1)**(counts[i,j]*counts[u,v])
    for key in counts:
        s *= inversion([cpos[x] for x in A if cell(x)==key])
    assert s == inversion(row)
    return s


def signed(n,es):
    # Directions, marked directions, and double use with a minus sign.
    if len(es)>n:
        return 0  # pigeonhole principle
    ans = 0
    for states in product(range(5),repeat=len(es)):
        out = [0]*n
        mark = []
        w = 1
        for t,(a,b) in zip(states,es):
            if t==4:
                out[a]+=1
                out[b]+=1
                w *= -1
            else:
                if t%2:
                    a,b = b,a
                out[a] += 1
                if t>=2:
                    mark.append((a,b))
                    w *= -1
        if max(out)>1 or sorted(x for x,y in mark)!=sorted(y for x,y in mark):
            continue
        ans += w*sign_of_ports(mark,2)
    return ans


def sign_checks():
    from itertools import permutations
    cases = 0
    for n in range(1,8):
        for p in permutations(range(n)):
            es = list(enumerate(p))
            R.shuffle(es)
            assert sign_of_ports(es, R.randrange(1,n+1))==inversion(p)
            cases += 1
    print('permutations and cell signs',cases)
    cases = 0
    for n in range(1,5):
        E = list(combinations(range(n),2))
        for mult in product(range(3),repeat=len(E)):
            es = [e for e,m in zip(E,mult) for _ in range(m)]
            assert signed(n,es)==forest(range(n),es)
            cases += 1
    print('multigraphs and signed sums',cases)


def pins_fit(pin,S):
    return all((x in S)==b for x,b in pin.items())


def container_checks():
    st = Counter()
    cases = 0
    for _ in range(140):
        n = R.randrange(2,8)
        P = [(x,y) for x in range(n) for y in range(x,n)]
        q = R.randrange(3,22)
        tr = [(*R.choice(P),R.randrange(q)) for _ in range(R.randrange(1,65))]
        r = R.randrange(0,q+1)
        d = R.choice([2,2,3])
        out = list(label_branches(range(n),tr,r,d,st))
        for s in assignments(range(n)):
            Y = {x for x in s if s[x]}
            paid = {a for x,y,a in tr if x in Y and y in Y}
            boxes = [b for p,f,b in out if pins_fit(p,Y)
                     and not any(x in Y and y in Y for x,y in f)]
            assert (len(boxes)==1 if len(paid)<=r else len(boxes)<=1)
            assert all(paid<=b for b in boxes)
            cases += 1
    print('trigger assignments',cases,dict(sorted(st.items())))
    assert all(st[key] for key in ('pair','star','owner'))
    st.clear()
    cases = 0
    for _ in range(12):
        n,m = 3,9
        E = [(x,y) for x in range(n) for y in range(m) if R.random()<.9]
        k,c = 2,R.randrange(1,8)
        out = list(link_branches(E,m,k,c,2,st))
        for s in assignments(range(n)):
            L = {x for x in s if s[x]}
            for t in assignments(range(m)):
                B = {y for y in t if t[y]}
                active = {(x,y) for x,y in E if x in L and y in B}
                deg = Counter(y for x,y in active)
                ok = m-len(B)<=k and sum(max(0,v-1) for v in deg.values())<=c
                boxes = [a for lp,rp,a in out if pins_fit(lp,L) and pins_fit(rp,B)]
                assert len(boxes)<=1 and (not ok or len(boxes)==1)
                assert all(active<=a for a in boxes)
                cases += 1
    print('link assignments',cases,dict(sorted(st.items())))
    assert st['left'] and st['right']


def weight_checks(both):
    st = Counter()
    modes = Counter()
    feasible = 0
    for trial in range(360):
        n = R.randrange(3,10)
        X = set(range(R.randrange(1,n//2+2)))
        E = [(u,v) for u in X for v in range(u+1,n) if R.random()<.57]
        E += [(R.randrange(len(X),v),v) for v in range(len(X)+1,n) if R.random()<.75]
        k = R.randrange(1,min(n,5)+1)
        kind = ('ordinary','independent','integer')[trial%3]
        w = [1]*n
        W = {e:[[int(kind!='independent'),1],[1,1]] for e in E}
        if kind=='integer':
            if both:
                w = [[R.randrange(-2,4),R.randrange(-2,4)] for v in range(n)]
            else:
                w = [R.randrange(-2,4) for v in range(n)]
            W = {e:[[R.randrange(-2,4) for i in range(2)] for j in range(2)] for e in E}
        got = solve(n,E,X,k,w,W,stats=st)
        want = brute(n,E,k,w,W)
        assert got==want,(trial,n,E,X,k,w,W,got,want)
        modes[kind] += 1
        adj,stubs,tr = forest_structure(n,E,X)
        bs = list(branches(n,E,X,k))
        for s in assignments(range(n)):
            Y = {x for x in s if s[x]}
            if n-len(Y)>k or not forest(Y,[(u,v) for u,v in E if u in Y and v in Y]):
                continue
            fired = {a for x,y,a in tr if x in Y and y in Y}
            assert len(fired)<=len(Y&X)+2*len((set(s)-Y)-X)
            found = [b for b in bs if pins_fit(b[0],Y) and
                     not any(x in Y and y in Y for x,y in b[1])]
            assert len(found)==1 and fired<=found[0][2]
            assert all(sum(x in Y for x,u in att)<=1 for C,ports,att in found[0][3])
            feasible += 1
    print('feasible graph assignments and LCA coverage',feasible)
    print('weighted comparisons',dict(sorted(modes.items())),dict(sorted(st.items())))
    if not both:
        return
    E = [(x,b) for x in range(3) for b in range(3,12)]
    dense = Counter()
    a = solve(12,E,{0,1,2},3,stats=dense)
    assert a==[0,0,3,28] and dense['left'] and dense['right']
    print('complete bipartite K(3,9)',a,dict(sorted(dense.items())))
    # Two junctions, a long path, a repeated X endpoint, several parallel
    # connections, and a single-port piece with no effect on connectivity.
    X = {0,1,2}
    E = [(0,3),(1,3),(3,4),(4,5),(5,6),(6,7),(1,7),(2,7),(0,5),
         (3,8),(0,8),(3,9),(0,9),(7,10),(10,11),(0,11),(1,11)]
    for one in (0,1):
        W = {e:[[one,1],[1,1]] for e in E}
        a = solve(12,E,X,5,tables=W,d=6)
        assert a==brute(12,E,5,[1]*12,W)
        print('junction example',('independent','ordinary')[one],a)


def cycle_checks():
    from math import comb
    for n in (7,101,1000):
        k = 6
        E = [(v,v+1) for v in range(n-1)]+[(0,n-1)]
        X = {0}
        a = solve(n,E,X,k)
        assert a==[0]+[comb(n,j) for j in range(1,k+1)]
        W = {e:[[0,1],[1,1]] for e in E}
        b = solve(n,E,X,k,tables=W)
        assert b==[0]+[n*comb(n-j,j)//(n-j) for j in range(1,k+1)]
        print('cycle',n,'through budget',k,'ordinary',a,'independent',b)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    container_checks()
    sign_checks()
    state = R.getstate()
    print('First suite with deletion activities')
    weight_checks(False)
    R.setstate(state)
    print('Second suite with both vertex entries')
    weight_checks(True)
    cycle_checks()
    print('All checks passed.')

