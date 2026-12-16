"""A complete small routing identity on basis vectors in the partial spectrum.

The code executes the translated endpoint projections in both directions,
the mask assignment to a common array, the middle operators and residual
correction.  The slot matching implementation is tested in check_arms.py.
Python 3.10+, no dependencies besides that file.
"""
from itertools import product, combinations
from random import Random
from check_arms import Field, radial, directed_alphabet, dot, minus

def verify(p,ell):
    rng=Random(25234+p)
    f=Field(p,p==2)
    add,mul=f.add,f.mul
    L,q,m=3,3,6
    root=f.roots(q)
    words=list(product(range(q),repeat=L))
    I=range(m)
    v0=(0,)*L
    P,co,B=radial(ell,p,L)
    R,g=directed_alphabet(ell,p,q,1,B)
    H=lambda u,v: root[dot(u,v)%q]
    def kernel(w,v):
        b=P[sum(c!=d for c,d in zip(w,v))]
        for i,j in zip(w,v):
            b=mul[b][R[i][j]]
        return b
    def total(terms):
        z=0
        for c in terms:
            z=add[z][c]
        return z
    lam={s: total(mul[H(s,w)][kernel(w,v0)] for w in words) for s in words}
    band={s for s in words if s.count(0)<len(co)}
    assert all(s in band or not c for s,c in lam.items())
    # These six omitted radius-one balls cover the label space.
    shifts=[(0,0,0),(0,0,1),(0,0,2),(1,1,0),(1,1,1),(2,2,2)]
    pre={(s,j):minus(s,shifts[j],q) for s in words for j in I}
    live={s:[j for j in I if pre[s,j] in band] for s in words}
    assert set(map(len,live.values()))=={3,4,5}
    # No singleton mask is needed. Choose a mask with a second query
    # that is known to be absent at the bucket.
    masks=list(combinations(I,2))
    index={(s,j):next(U for U in masks if j in U and
                       set(U).intersection(live[s])=={j})
           for s in words for j in live[s]}
    scale=pow(len(words),-1,p)
    def collect(row,key,c):
        new=add[row.get(key,0)][c]
        if new: row[key]=new
        else: row.pop(key,None)
    def neg(c):
        return mul[p-1][c]
    def shift(key,j,b):
        x,u=key
        return x[:j]+((x[j]+b)%ell,)+x[j+1:],u
    def arm(key,j,v,direction):
        x,u=key
        dx=a*direction*sum(g[c][b]*u[r*q+b] for r,c in enumerate(v)
                           for b in range(q))
        xx,_=shift(key,j,dx)
        new=list(u)
        for r,c in enumerate(v):
            new[r*q+c]=(new[r*q+c]+direction*y[j])%ell
        return xx,tuple(new)
    def bridge(key,j,w,v):
        x,u=key
        dx=a*sum((g[c][b]-g[d][b])*u[r*q+b]
                 for r,(c,d) in enumerate(zip(v,w)) for b in range(q))
        xx,_=shift(key,j,dx)
        new=list(u)
        for r,(c,d) in enumerate(zip(v,w)):
            new[r*q+c]=(new[r*q+c]+y[j])%ell
            new[r*q+d]=(new[r*q+d]-y[j])%ell
        return xx,tuple(new)
    cases=0
    for a in range(1,ell):
        for v in words:
            y=tuple(rng.randrange(ell) for j in I)
            key=(tuple(rng.randrange(ell) for j in I),
                 tuple(rng.randrange(ell) for _ in range(L*q)))
            C=[rng.randrange(1,f.n) for j in I]
            actual,expected={},{}
            for j in I:
                collect(expected,(v,shift(key,j,a*y[j])),C[j])
            for s in words:
                forward={U:{} for U in masks}
                for U in masks:
                    for j in U:
                        freq=pre[s,j]
                        if freq in band:
                            collect(forward[U],arm(key,j,v,1),H(freq,v))
                backward={U:{} for U in masks}
                for j in live[s]:
                    U=index[s,j]
                    assert not backward[U]
                    for z,c in forward[U].items():
                        mid=mul[mul[C[j]][lam[pre[s,j]]]][c]
                        collect(backward[U],shift(z,j,a*y[j]),mid)
                for U,vals in backward.items():
                    for i in U:
                        freq=pre[s,i]
                        if freq not in band: continue
                        for w in words:
                            fac=mul[scale][root[-dot(freq,w)%q]]
                            for z,c in vals.items():
                                collect(actual,(w,arm(z,i,w,-1)),mul[fac][c])
            for w in words:
                residual=add[int(w==v)][neg(kernel(w,v))]
                if residual:
                    for j in I:
                        collect(actual,(w,bridge(key,j,w,v)),mul[residual][C[j]])
            assert expected==actual
            cases+=1
    print(f'F{f.n} radix {ell}, {m} queries, {len(words)} labels, '
          f'{len(masks)} pair masks, occupancy 3 to 5, {cases} exact columns passed')

if __name__=='__main__':
    if not __debug__: raise SystemExit('Assertions must be enabled')
    verify(2,3)
    verify(7,2)
