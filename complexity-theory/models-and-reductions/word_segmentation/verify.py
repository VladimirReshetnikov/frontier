"""Finite checks for 'The state cost of word segmentation'. Python 3.9+, no extras."""
from itertools import product
from collections import Counter
from random import Random

def edges(m,c,p):
    if c=='I': return [p]
    if c=='E': return [p^1]
    if c=='O': return [p] if p in (0,m-1) else [p+1 if p%2 else p-1]
    if c=='X': return [1-p if p<2 else p]
    if c=='F': return [0,1] if p==0 else [p]
    if c=='D': return [] if p==0 else [p]
    raise ValueError(c)

commands='IEOXFD'

def cycle(m):
    return list(range(0,m,2))+list(reversed(range(1,m,2)))

def trans(m,a,b):
    if a==b:return ''
    P=cycle(m)
    i,j=P.index(a),P.index(b)
    # The t-th conjugate swaps P[t-1] and P[t].
    def edge(t):
        t=t%m
        return 'EO'*((-t)%m)+'X'+'EO'*t
    chain=[edge(t) for t in range(i+1,i+1+(j-i)%m)]
    return ''.join(chain+chain[-2::-1])

def local(m,c,x,y=None):
    if y is None: y=1 if x!=1 else 0
    s=trans(m,x,0)
    t=trans(m,x if y==0 else y,1)
    return s+t+c+t+s

def compile_matrix(A):
    h=len(A); m=h*2
    w=[]
    for i,j in product(range(h),repeat=2):
        if A[i][j]: w.append(local(m,'F',i,h+j))
    for i in range(h):w.append(local(m,'D',i))
    for i in range(h):w.append(trans(m,i,h+i))
    return ''.join(w)+'I'

def matrix(h,z):
    return [[(z>>(h*i+j))&1 for j in range(h)] for i in range(h)]
def run(h,w,initial):
    x=initial+[0]*h
    for c in w:
        y=[0]*(2*h)
        for p,k in enumerate(x):
            if k:
                for q in edges(2*h,c,p):y[q]+=k
        x=y
    return x

def token(b,r,p,c):
    m=b**r
    digs=lambda q:[q//(b**i)%b for i in range(r)]
    v=digs(p)
    up=[(u-t)%b for u,t in zip(digs((p+1)%m),v)]
    down=[(t-u)%b for u,t in zip(digs((p-1)%m),v)]
    assert set(up+down)<={0,1}
    return ((p==0,p==1,p==m-1,p%2),c if p==m-1 else '.',tuple(up),tuple(down),tuple(v))

def displacements(f,c):
    zero,one,last,odd=f
    if c=='I': return {0}
    if c=='E': return {-1 if odd else 1}
    if c=='O': return {0 if zero or last else (1 if odd else -1)}
    if c=='X': return {1} if zero else ({-1} if one else {0})
    if c=='F': return {0,1} if zero else {0}
    if c=='D': return set() if zero else {0}
    raise ValueError(c)

def sweeps(b,r,tokens):
    C=[t[1] for t in tokens if t[1]!='.']
    if len(C)!=1:return set()
    valid=displacements(tokens[0][0],C[0])
    for i in range(r):
        forward=(i%2==0)
        phase=(-i)%r
        acc=0
        wraps=0
        for j in (range(len(tokens)) if forward else reversed(range(len(tokens)))):
            t=tokens[j]
            for a in (range(r) if forward else reversed(range(r))):
                if not forward: phase=(phase-1)%r
                if phase==0:
                    assert a==i
                    wraps+=int(acc+t[2][a]>=b)
                    assert wraps<=1
                    acc=(acc+t[2][a])%b
                    if j==0: expected={1:t[2][a],0:0,-1:(-t[3][a])%b}
                if forward: phase=(phase+1)%r
            if (t[2][i+1] if i+1<r else t[1]!='.'):wraps=0
        assert phase==(-i)%r
        valid={e for e in valid if expected[e]==acc}
    return valid

def test_digits():
    count=0
    for b,r in [(2,1),(4,1),(2,2),(2,3),(2,4),(4,2),(6,2)]:
        m=b**r
        for c in commands:
            row=[token(b,r,p,c) for p in range(m)]
            for p,q in product(range(m),repeat=2):
                s=row[p:]+row[:q]
                assert sweeps(b,r,s)==({q-p} if q in edges(m,c,p) else set())
                assert not sweeps(b,r,s+row)
                count+=1
    return count

def dictionary(m):
    return {'a'*(m-1-p)+c+'a'*q for c in commands for p in range(m) for q in edges(m,c,p)}

def parse(w,words):
    ns=sorted(set(map(len,words))); f=[1]+[0]*len(w)
    for i in range(1,len(w)+1):
        f[i]=sum(f[i-j] for j in ns if i>=j and w[i-j:i] in words)
    return f[-1]

def test_core():
    n=0; rng=Random(129)
    for h in (2,3,4,5):
        m=2*h; P=cycle(m)
        assert all(edges(m,'O',edges(m,'E',P[i])[0])==[P[(i+1)%m]] for i in range(m))
        for x in range(m):
            for y in range(m):
                perm=list(range(m)); perm[x],perm[y]=perm[y],perm[x]
                for p in range(h):
                    assert run(h,trans(m,x,y),[int(i==p) for i in range(h)])[perm[p]]==1
        ints=range(1<<(h*h)) if h<4 else [rng.getrandbits(h*h) for _ in range(10)]
        for z in ints:
            A=matrix(h,z); w=compile_matrix(A)
            for i in range(h):
                assert run(h,w,[int(i==j) for j in range(h)])==A[i]+[0]*h
            n+=1
    h=2; D=dictionary(4)
    words=[compile_matrix(matrix(2,z)) for z in range(16)]
    for a,b in product(range(16),repeat=2):
        A,B=matrix(2,a),matrix(2,b)
        w=words[15]+words[a]+words[b]+words[15]
        assert parse(''.join('aaa'+c for c in w),D)==sum(A[i][k]*B[k][j] for i,k,j in product(range(h),repeat=3))
    return n

# Three wildcard lengths. At a microstep the current letter effects
# the indicated operation in coordinates moving with the zero cycle.
G={'I':[2,0,-1,1,5,3,2,4],'S':[2,0,0,4,2,1,5,4],'F':[2,0,0,2,4,5,4]}
def check_local():
    for A,B in [(1,0),(0,1)]:
        for name,target in [('I',(A,B)),('S',(B,A)),('F',(A+B,A))]:
            z=Counter({0:A,2:B})
            for x in G[name]:
                z[x+3]=z[x]; z[x+2]+=z[x]; z[x]=0
            assert (z[6],z[8])==target and sum(z.values())==A+B+(A if name=='F' else 0)
def schedule(A):
    h=len(A); m=12*h; s=0
    for t in range(6*h):
        pairbase=(t+h-1)%2
        groups=[]
        for i in range(h):
            pos=(2*i+pairbase)%(2*h)
            k='I'
            if pos!=2*h-1:
                # Before encounter i,j their left slot is i+j.
                a=(pos+h-1-t)//2; b=pos-a
                if 0<=a<h and 0<=b<h and t==h-1-a+b:
                    k='F' if A[a][b] else 'S'
            p=s+6*pos
            op=[0,0,2,2]+[4+x for x in G[k]]+[None]*(8-len(G[k]))+[12,12,14,14]
            groups.append((p,op))
        for step in range(16):
            yield {(-(p+op[step]))%m for p,op in groups if op[step] is not None}
        s=(s+10)%m
    assert s==0
    yield {(-6*i+3)%m for i in range(h,2*h)}

def raw(A):
    m=12*len(A)
    for step in schedule(A):
        for j in range(m):
            yield int(j in step)

def simulate(h,word,row):
    m=12*h; states={6*row:1}
    for c in word:
        new={}
        for p,v in states.items():
            if c and p==3:continue
            for q in ((3,4) if c and p==0 else ((p+1)%m,)):
                new[q]=new.get(q,0)+v
        states=new
    return states

def test_pattern():
    rng=Random(31); count=0
    for h in (2,3,4,5,6):
        zs=range(16) if h==2 else [rng.getrandbits(h*h) for _ in range(10)]
        for z in zs:
            A=matrix(h,z)
            word=bytes(raw(A))
            assert len(word)==12*h*(96*h+1)
            for i in range(h):
                target={6*j:1 for j in range(h) if A[i][j]}
                assert simulate(h,word,i)==target
            count+=1
    return count

def test_profiles():
    # Every pair of partial functions on a two-element state space.
    # Columns of the Boolean update determine its action on any set.
    count=0
    maps=list(product((-1,0,1),repeat=2))
    def image(f,x):
        vals=[f[i] for i in (0,1) if x & (1<<i)]
        if -1 in vals or len(set(vals))<len(vals): return None
        return sum(1<<v for v in vals)
    for f,g in product(maps,repeat=2):
        for r in range(1,5):
            P=[(x,y) for x,y in product(range(4),repeat=2)
               if bin(x).count('1')+bin(y).count('1')<=r]
            for x,y in P:
                # Explicit direct transition with defined, distinct exits.
                direct=set()
                for u,v in P:
                    ok=True
                    for src,dst,h in ((x,u,f),(v,y,g)):
                        out=[h[i] for i in range(2) if src>>i&1]
                        if sorted(out)!=[i for i in range(2) if dst>>i&1]:
                            ok=False
                    if ok: direct.add((u,v))
                # Two phase OR then gather.
                w={(image(f,x),y)} if image(f,x) is not None else set()
                fast={(u,v) for u,v in P if (u,image(g,v)) in w}
                assert fast==direct
                count+=1
    return count

if __name__=='__main__':
    check_local()
    print("Profile update columns:",test_profiles())
    print('Tag and displacement tests:',test_digits())
    print('Command programs:',test_core())
    print('Exact dictionary parse counts for two relations:',256)
    print('Binary three-pattern programs:',test_pattern())
    print('All checks passed.')
