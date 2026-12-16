"""Direct support check for the exceptional two-relation example.
Uses a union of ordinal translates at each degree-two coefficient.
No formula for h_ij or for the cost of a shift is used to count."""
from levels import b,digits,suffix

def weights(k):
    a=(k-3)//2
    h=k-3-a
    columns=[(1,1)]*a+[(-1,-1)]*h+[(1,-1),(-1,1),(1,0)]
    unit=a*h
    w=[h]*a+[2*a]*h+[unit,2*unit,2*unit]
    # The pivot columns are (1,1) and (1,-1). Add successively
    # smaller independent kernel directions by a base-ten construction.
    for j,(x,y) in enumerate(columns):
        if j in (0,k-3): continue
        w=[10*v for v in w]
        w[j]+=2
        w[0]-=x+y
        w[k-3]-=x-y
    assert min(w)>0
    for row in zip(*columns):
        assert sum(x*y for x,y in zip(row,w))==0
    return w,a

def run(q,r):
    k=q+r
    w,a=weights(k)
    if (q,r)==(8,0):
        w=[89,96,107,21,98,56,97,82]
        a=2
    p=1<<r
    T=sum(5**i for i in range(q))
    V=suffix([5**i for i in range(q)])
    coeff=[None]*k
    j0=0
    for j,copies in digits(p*q).items():
        for _ in range(copies):
            assert j0<a and j<=q-2
            delta=5**(q-1)-sum(5**i for i in range(j,q-1))
            coeff[j0]=3*T*j0
            coeff[j0+a]=3*T*j0+delta
            j0+=1
    unused=iter(range(j0,j0+k))
    for i,x in enumerate(coeff):
        if x is None: coeff[i]=next(unused)*3*T
    assert len(set(coeff))==k
    # For each possible coefficient at degree two find all possible
    # final labels. At that coefficient take the actual union of tails.
    marks={}
    for mask in range(1,1<<k):
        s=sum(x for i,x in enumerate(w) if mask>>i&1)
        marks[s]=marks.get(s,0)|mask
    assert 1+sum(t.bit_count() for t in marks.values())==b(k)-1
    tails=[{(x+j,y) for x,y in V} for j in coeff]
    total=len(V)
    for m in marks.values():
        u=set()
        for i,A in enumerate(tails):
            if m>>i&1: u.update(A)
        total+=len(u)
    loss=b(q)*b(k)-total
    assert loss==3*p*q*((1<<(q-2))+1)+1
    print('q, r, support, deficit',q,r,total,loss)

if __name__=='__main__':
    assert __debug__
    run(8,0)
    run(8,1)
    run(9,0)
