"""Count-only frontier. Persistent command log plus a resumable run merger.
Uses the same operation tuples as ranksort.apply. No third-party modules.
"""
from __future__ import annotations
from dataclasses import replace
from ranksort import (Bin, Index, cell, compose, sat, inc, num, mass,
                      below, kth, Version)

def link(a,b):
    return Bin(num(a)+num(b),mass(a)+mass(b),a,b) if a or b else None

def divide(t,k,w):
    if k==0: return None,t
    if k==t.n: return t,None
    if not w:
        x=t.s//t.n
        return Bin(k,x*k),Bin(t.n-k,x*(t.n-k))
    m=num(t.l)
    if k<m:
        a,b=divide(t.l,k,w-1)
        return link(a,None),link(b,t.r)
    a,b=divide(t.r,k-m,w-1)
    return link(t.l,a),link(None,b)

def trim(t,w,clip):
    if clip is None: return t
    a,b=clip
    i=below(t,None,w,a)[0]
    j=below(t,None,w,b+1)[0]
    _,tail=divide(t,i,w)
    mid,_=divide(tail,j-i,w) if tail else (None,None)
    if i: mid=inc(mid,w,a,i)
    if j<t.n: mid=inc(mid,w,b,t.n-j)
    return mid

# A leaf is either a sorted trie (real keys), a thresholded base slice,
# or a homogeneous string of bits. ones is used only during bit replay.
@cell
class R:
    n:int
    ones:int=0
    h:int=1
    a:R|None=None
    b:R|None=None
    trie:Bin|None=None
    view:tuple|None=None
    rev:bool=False
    tag:tuple|None=None

def view(idx,i,j,z):
    if i==j: return None
    c=below(idx.at(j),idx.at(i),idx.bits,z)[0]
    return R(j-i,c,view=(idx,i,z))

def run(t,rev=False):
    return R(t.n,trie=t,rev=rev)

def act(r,rev=False,tag=None):
    if not r or not (rev or tag): return r
    return replace(r,rev=r.rev^rev,tag=compose(r.tag,tag))

def sons(t):
    x,y=(t.b,t.a) if t.rev else (t.a,t.b)
    return act(x,t.rev,t.tag),act(y,t.rev,t.tag)

def pair(a,b):
    return R(a.n+b.n,a.ones+b.ones,1+max(a.h,b.h),a,b)

def fix(a,b):
    if a.h>b.h+1:
        p,q=sons(a)
        if p.h>=q.h: return pair(p,pair(q,b))
        m,n=sons(q)
        return pair(pair(p,m),pair(n,b))
    if b.h>a.h+1:
        p,q=sons(b)
        if p.h<=q.h: return pair(pair(a,p),q)
        m,n=sons(p)
        return pair(pair(a,m),pair(n,q))
    return pair(a,b)

def join(a,b):
    if not a or not b: return a or b
    if a.h>b.h+1:
        p,q=sons(a)
        return fix(p,join(q,b))
    if b.h>a.h+1:
        p,q=sons(b)
        return fix(join(a,p),q)
    return pair(a,b)

def split(t,i,w):
    if i==0: return None,t
    if i==t.n: return t,None
    if t.a:
        a,b=sons(t)
        if i<=a.n:
            x,y=split(a,i,w)
            return x,join(y,b)
        x,y=split(b,i-a.n,w)
        return join(a,x),y
    k=t.n-i if t.rev else i
    if t.trie:
        l,r=divide(trim(t.trie,w,t.tag),k,w)
        x,y=run(l),run(r)
    elif t.view:
        idx,j,z=t.view
        x,y=view(idx,j,j+k,z),view(idx,j+k,j+t.n,z)
    else:
        x,y=R(k,k if t.ones else 0),R(t.n-k,t.n-k if t.ones else 0)
    return (act(y,True),act(x,True)) if t.rev else (x,y)

def isolate(t,i,j,w):
    a,bc=split(t,i,w)
    b,c=split(bc,j-i,w)
    return a,b,c

def pop(t):
    if not t.a: return t,None
    a,b=sons(t)
    f,rest=pop(a)
    return f,join(rest,b)

def at(t,i,w):
    tag=None
    while True:
        if t.rev: i=t.n-1-i
        tag=compose(t.tag,tag)
        if not t.a: break
        if i<t.a.n: t=t.a
        else:
            i-=t.a.n
            t=t.b
    x=kth(t.trie,None,w,i)
    return sat(x,*tag) if tag else x

def change(t,op,w,z=None):
    kind,i,j,*p=op
    if i==j: return t
    a,b,c=isolate(t,i,j,w)
    if kind=='sort':
        if z is None: return Sorting(a,b,c,p[0])
        m=b.ones
        b=act(join(R(m,m) if m else None,R(b.n-m) if m<b.n else None),p[0])
    elif kind=='clip':
        if z is None:
            b=act(b,tag=tuple(p))
        elif z<=p[0]: b=R(b.n)
        elif z>p[1]: b=R(b.n,b.n)
    elif kind=='copy': b=isolate(t,p[0],p[0]+j-i,w)[1]
    elif kind=='rev': b=act(b,True)
    elif kind=='move': a,c=split(join(a,c),p[0],w)
    else: raise ValueError(kind)
    return join(a,join(b,c))

# Explicit stack. Each collision consumes one logical trie node. Return
# frames and empty-side calls also count as units in the scheduler.
@cell
class Sorting:
    a:R|None
    rest:R|None
    c:R|None
    rev:bool
    acc:Bin|None=None
    stack:tuple=()

    def step(self,w):
        if not self.stack:
            if not self.rest:
                return join(self.a,join(run(self.acc,self.rev),self.c))
            x,r=pop(self.rest)
            return replace(self,rest=r,stack=(('call',self.acc,trim(x.trie,w,x.tag),w),))
        f,*tail=self.stack
        tail=tuple(tail)
        if f[0]=='join':
            return replace(self,acc=link(f[1],self.acc),stack=tail)
        if f[0]=='right':
            return replace(self,stack=(('call',*f[1:]),('join',self.acc))+tail)
        _,p,q,d=f
        if not p or not q: return replace(self,acc=p or q,stack=tail)
        if d==0: return replace(self,acc=Bin(p.n+q.n,p.s+q.s),stack=tail)
        return replace(self,stack=(('call',p.l,q.l,d-1),('right',p.r,q.r,d-1))+tail)

@cell
class Job:
    old:Index
    tape:tuple
    out:Index
    forward:tuple=()
    init:int=0
    tree:R|Sorting|None=None

    def step(self):
        w=self.old.bits
        if self.tape:
            op,rest=self.tape
            return replace(self,tape=rest,forward=(op,self.forward))
        if self.init<self.old.size:
            t=run(inc(None,w,self.old.value(self.init)))
            return replace(self,init=self.init+1,tree=join(self.tree,t))
        if isinstance(self.tree,Sorting):
            return replace(self,tree=self.tree.step(w))
        if self.forward:
            op,rest=self.forward
            return replace(self,forward=rest,tree=change(self.tree,op,w))
        return replace(self,out=self.out.append(at(self.tree,self.out.size,w)))

def check(op,n,w,k):
    kind,i,j,*p=op
    if not (0<=i<=j<=n): raise IndexError(op)
    if kind=='sort' and len(p)==1 and type(p[0]) is bool: return
    if kind=='rev' and not p: return
    if kind=='clip' and len(p)==2 and 0<=p[0]<=p[1]<(1<<w): return
    if kind in ('move','copy') and len(p)==1 and 0<=p[0]<=n-j+i:
        if kind=='move' or j-i<=(n+k-1)//k: return
    raise ValueError(op)

@cell
class Light:
    base:Index
    k:int
    tape:tuple=()
    age:int=0
    job:Job|None=None
    suffix:tuple=()

    @staticmethod
    def build(values,bits,epoch):
        v=Version.build(values,bits,epoch)
        return Light(v.root.base,epoch)

    def edit(self,op):
        op=tuple(op)
        n,w,k=self.base.size,self.base.bits,self.k
        check(op,n,w,k)
        tape=(op,self.tape)
        if self.job is None and self.age<k:
            return Light(self.base,k,tape,self.age+1)
        job=self.job or Job(self.base,self.tape,Index(w,n.bit_length()))
        suffix=(op,self.suffix)
        age=self.age+1 if self.job else 1
        # Frozen tape has exactly k commands. See the ledger in the paper.
        budget=(128*(w+1)*(n+k)+k-1)//k
        for _ in range(budget):
            if job.out.size==n: break
            job=job.step()
        if age==k:
            assert job.out.size==n
            return Light(job.out,k,suffix,k)
        return Light(self.base,k,tape,age,job,suffix)

    def count_lt(self,i,j,z):
        n,w=self.base.size,self.base.bits
        if not 0<=i<=j<=n: raise IndexError((i,j))
        if i==j: return 0
        t=view(self.base,0,n,z)
        tape=self.tape
        ops=[]
        while tape:
            op,tape=tape
            ops.append(op)
        for op in reversed(ops):
            t=change(t,op,w,z)
        return isolate(t,i,j,w)[1].ones

    def quantile(self,i,j,k):
        if not 0<=i<j<=self.base.size or not 0<=k<j-i:
            raise IndexError((i,j,k))
        a,b=0,1<<self.base.bits
        while b-a>1:
            m=(a+b)//2
            if self.count_lt(i,j,m)>k: b=m
            else: a=m
        return a

    def get(self,i):
        return self.quantile(i,i+1,0)
