"""Optional exact checks for How many shears make a matrix?

Run python check_lengths.py with Python 3.10+ and SymPy.
The examples check the formulas, not the general mathematical arguments.
"""
from itertools import product
import sympy as s

def U(a):
    return s.Matrix([[1, a], [0, 1]])

def V(a):
    return U(a).T

def four_shears():
    x, w = s.symbols("x w")
    p = x*w**2 + x*w - 1
    v, y = 1/(x*(1+w)), x**2*(1+w)**2/p

    def cocycle(g, h):
        left = [g.inv()*g.diff(t) for t in (x,w)]
        right = [h.diff(t)*h.inv() for t in (x,w)]
        return s.factor((left[0]*right[1] - left[1]*right[0]).trace())

    def shear(t, r):
        return V(t)*U(r)*V(-t)

    def correction(t, r):
        return cocycle(V(t), U(r)) + cocycle(V(t)*U(r), V(-t))

    a, b, c = U(x), V(1), shear(w, x/p)
    assert (a*b*c - shear(v, y)).applyfunc(s.factor) == s.zeros(2)
    assert (a*b*c*shear(v, -y) - s.eye(2)).applyfunc(s.factor) == s.zeros(2)
    answer = cocycle(a,b)+cocycle(a*b,c)+correction(w, x/p)-correction(v,y)
    assert s.factor(answer + 2/p) == 0
    print("Four-shear identity and coefficient of dx wedge dw passed.")

def unit(d,i,j):
    z = s.zeros(d)
    z[i,j] = 1
    return z

def polygon(pairs, singles, expected):
    """Construct the full alternating matrix before restricting to closure.

    Each free matrix has d^2-1 Lie algebra directions. For a puncture
    we include all conjugating directions, including redundant ones.
    """
    d = (pairs[0][0] if pairs else singles[0]).rows
    I = s.eye(d)
    generators = [unit(d,i,j) for i,j in product(range(d),repeat=2) if i!=j]
    generators += [unit(d,i,i)-unit(d,0,0) for i in range(1,d)]
    dim = len(generators)
    n = dim*(2*len(pairs)+len(singles))
    gram = s.zeros(d*d)
    for i,j in product(range(d),repeat=2):
        gram[d*i+j,d*j+i]=1
    def move(prefix, index):
        a = s.zeros(d*d,n)
        ip = prefix.inv()
        for k,X in enumerate(generators):
            a[:,index*dim+k] = (prefix*X*ip).reshape(d*d,1)
        return a

    prefix, total, area = I, s.zeros(d*d,n), s.zeros(n)
    for j,(a,b) in enumerate(pairs):
        for g,index,inverse in [(a,2*j,False),(b,2*j+1,False),
                                (a.inv(),2*j,True),(b.inv(),2*j+1,True)]:
            displacement = -move(prefix*g,index) if inverse else move(prefix,index)
            area += total.T*gram*displacement
            total += displacement
            prefix = prefix*g
    for j,c in enumerate(singles):
        assert (c-I)**d == s.zeros(d)
        index = 2*len(pairs)+j
        x = move(prefix,index)
        displacement = x-move(prefix*c,index)
        area += (total+x).T*gram*displacement
        total += displacement
        prefix = prefix*c
    assert prefix == I
    # Restrict to the kernel of the linearized product.
    ker = s.Matrix.hstack(*total.nullspace())
    assert n-ker.cols == dim, "Non-scalar common commutant"
    restricted = ker.T*(area-area.T)*ker
    actual = restricted.rank()
    assert actual == expected, (actual,expected)
    print(f"Dimension {d}, pairs {len(pairs)}, single edges {len(singles)}."
          f" Closing rank {dim}, form rank {actual}.")

def examples():
    for d in [2,3,4]:
        I = s.eye(d)
        e = [unit(d,i,(i+1)%d) for i in range(d)]
        cycle = [g for E in e for g in (I+E,I-E)]
        polygon([],cycle,2*(d-1)**2)
        diag = s.diag(*[s.Integer(2)**(2*i+1-d) for i in range(d)])
        shift = sum(e,s.zeros(d))
        shift[0,1] = (-1)**(d-1)
        polygon([(diag,shift),(shift,diag)],[],2*(d*d-1))
        for u,rank in [(I+sum(e[:-1],s.zeros(d)),d*(d-1)),
                       (I+sum((unit(d,0,i) for i in range(1,d)),s.zeros(d)),2*(d-1))]:
            c = diag*u*diag.inv()*u.inv()
            polygon([(u,diag)],[c],rank)
    # Odd-dimensional triple on symmetric square, with its non-split extension.
    a = s.Matrix([[1,2,4],[0,1,4],[0,0,1]])
    b = s.Matrix([[1,0,0],[-4,1,0],[4,-2,1]])
    for d in [3,4]:
        if d == 4:
            a = a.row_join(s.Matrix([0,0,1])).col_join(s.Matrix([[0,0,0,1]]))
            b = b.row_join(s.Matrix([2,0,0])).col_join(s.Matrix([[0,0,0,1]]))
        triple = [a,b,(a*b).inv()]
        assert all((g-s.eye(d)).rank()==d-1 for g in triple)
        polygon([],triple,(d-1)*(d-2))

def partitions(n,low=1):
    if n==0:
        yield ()
    for k in range(low,n+1):
        for rest in partitions(n-k,k):
            yield (k,)+rest

def discrete():
    count=0
    for d in range(2,16):
        h=d*d-1
        for q in range(2,26):
            j=min(d,q//2)
            best=2*(j-1)*(q-j-1)
            assert max(2*(k-1)*(q-k-1) for k in range(1,d+1))==best
        for sizes in partitions(d):
            r=len(sizes)
            for m,q in product(range(6),range(16)):
                base=2*m*(r-1)+(2*m-2)*sum(k*k-1 for k in sizes)
                un=base+q*sum(k*(k-1) for k in sizes)
                sh=base+2*q*(max(sizes)-1)
                if m==0:
                    if q>=3:
                        assert un<=q*d*(d-1)-2*h
                    # For shears, first allocate n_i+1 to each nontrivial
                    # block, then allocate all remaining letters to the largest.
                    rest=q-sum(k+1 for k in sizes if k>1)
                    if rest>=0 and q>=2:
                        j=min(d,q//2)
                        assert 2*rest*(max(sizes)-1)<=2*(j-1)*(q-j-1)
                elif m==1 and q==0:
                    assert un==sh and un<=2*(d-1)
                else:
                    assert un<=2*(m-1)*h+q*d*(d-1)
                    assert sh<=2*(m-1)*h+2*q*(d-1)
                count += 1
    print(f"Checked {count} combinations of partition, genus and factor budget.")

def turns():
    # The old junction has colors p,a,t,...,t,b,q and the new one p,c,q.
    # Zero also covers an absent neighbor or cancelled segment.
    colors=[(0,0),(1,0),(0,1),(-1,0),(0,-1)]
    def det(u,v):
        return u[0]*v[1]-u[1]*v[0]
    errors=[]
    for p,a,t,b,q,c in product(colors,repeat=6):
        before=det(p,a)+det(a,t)+det(t,b)+det(b,q)
        after=det(p,c)+det(c,q)
        errors.append(abs(before-after))
    assert max(errors)==4
    # Rebuild the word from the distinct rational parameter basis vectors.
    for N in range(1,10):
        basis=[s.eye(4*N)[:,i] for i in range(4*N)]
        def line(v):
            return tuple(v/next(x for x in v if x))
        table={}
        def assign(v,c):
            assert table.setdefault(line(v),c)==c
        word=[]
        for i in range(N):
            r,ri,t,ti=basis[4*i:4*i+4]
            rn=basis[4*((i+1)%N)]
            assign(ri,(1,0)); assign(ti,(-1,0))
            assign(r+t,(0,1)); assign(t-r,(0,-1)); assign(rn-t,(0,-1))
            for a,b in [(r,-ri),(t,-ti),(-r,ri),(-t,ti)]:
                for direction,v in [('U',a),('V',b),('U',a)]:
                    if word and word[-1][0]==direction:
                        word[-1]=(direction,word[-1][1]+v)
                    else:
                        word.append((direction,v))
        word[-1]=('U',word[-1][1]+word[0][1])
        cs=[table[line(v)] for _,v in word[1:]]
        assert len(cs)==8*N and sum(det(x,y) for x,y in zip(cs,cs[1:]+cs[:1]))==8*N
    print(f"Verified {len(errors)} local color patterns and cyclic scores through N=9.")

if __name__=='__main__':
    four_shears()
    examples()
    discrete()
    turns()
    print("All exact checks passed.")
