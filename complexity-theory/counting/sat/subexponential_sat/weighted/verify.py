#!/usr/bin/env python3
"""Exact finite checks; the oracle below enumerates wires, not the fast contractor."""
from itertools import product
from random import Random
from math import lcm
import json


def check(condition, label):
    if not condition:
        raise RuntimeError(label)


def bits(n):
    return product(range(2), repeat=n)


def prime_powers(M):
    sieve = bytearray(b'\x01') * (M+1)
    sieve[:2] = b'\0\0'
    out = []
    for p in range(2, M+1):
        if sieve[p]:
            sieve[p*p:M+1:p] = b'\0' * len(sieve[p*p:M+1:p])
            q = p
            while q*p <= M:
                q *= p
            out.append(q)
    return out


def convolution(a, b, ell, mask):
    c = [0] * min(len(a)+len(b)-1, ell)
    for i,x in enumerate(a):
        for j,y in enumerate(b[:ell-i]):
            c[i+j] = (c[i+j]+x*y) & mask
    return c


def direct(ports, tables, s):
    z=0
    for x in bits(s):
        t=1
        for ps,tab in zip(ports,tables):
            t *= tab[tuple(x[e] for e in ps)]
        z += t
    return z


def residue_oracle(ports, tables, s, q):
    """Digit-polynomial reduction, using direct contraction in the truncated ring."""
    v=len(ports); b=(q-1).bit_length(); ell=v*(b-1)+1
    p=s+v*b.bit_length()+1; mask=(1<<p)-1
    digits=[{x:[((w%q)>>j)&1 for j in range(b)] for x,w in tab.items()} for tab in tables]
    coeff=[0]*ell
    for x in bits(s):
        h=[1]
        for ps,tab in zip(ports,digits):
            h=convolution(h,tab[tuple(x[e] for e in ps)],ell,mask)
        for i,c in enumerate(h):
            coeff[i]=(coeff[i]+c)&mask
    check(max(coeff,default=0)<=2**s*b**v,'coefficient bound')
    z=0
    for c in reversed(coeff):
        z=(2*z+c)%q
    return z


def crt_add(a,P,b,q):
    return a+P*(((b-a)*pow(P,-1,q))%q),P*q


def lifted_exact(ports,tables,s):
    v=len(ports); B=max(1,max(abs(w).bit_length() for t in tables for w in t.values()))
    H=s+v*B; a=0; P=1; calls=0
    for q in prime_powers(4*(H+2)):
        a,P=crt_add(a,P,residue_oracle(ports,tables,s,q),q); calls+=1
        if P>2**(H+1):
            break
    check(P>2**(H+1),'CRT range')
    return (a if 2*a<P else a-P),calls

# Network with explicit ordered half-edge IDs, tables, and transfer matrices.
# Matrices are indexed by the bit at the first and second half-edge respectively.
I=((1,0),(0,1))

def mm(A,B):
    return tuple(tuple(sum(A[i][j]*B[j][k] for j in range(2)) for k in range(2)) for i in range(2))


def transpose(A):
    return tuple(zip(*A))


def graph_count(V,E):
    ps=sorted({p for ports,_ in V.values() for p in ports}); pos={p:i for i,p in enumerate(ps)}
    z=0
    for x in bits(len(ps)):
        t=1
        for ports,T in V.values(): t*=T[tuple(x[pos[p]] for p in ports)]
        for a,b,W in E.values(): t*=W[x[pos[a]]][x[pos[b]]]
        z+=t
    return z


def compress(V,E):
    V={k:(list(ps),dict(T)) for k,(ps,T) in V.items()}; E=dict(E)
    scale=1; nxt=max(E,default=-1)+1; steps={'isolated':0,'leaf':0,'path':0,'loop':0}
    def endpoint(p):
        return next(v for v,(ps,_) in V.items() if p in ps)
    def edge(p):
        for eid,(a,b,W) in E.items():
            if p==a:return eid,b,W
            if p==b:return eid,a,transpose(W)
        raise ValueError(p)
    while True:
        v=next((v for v,(ps,_) in V.items() if len(ps)<=2),None)
        if v is None:break
        ps,T=V[v]; d=len(ps)
        if d==0:
            scale*=T[()]; del V[v]; steps['isolated']+=1
        elif d==1:
            e,b,W=edge(ps[0]); w=endpoint(b); Q,S=V[w]; j=Q.index(b)
            msg=[sum(T[(a,)]*W[a][t] for a in range(2)) for t in range(2)]
            newQ=Q[:j]+Q[j+1:]
            V[w]=(newQ,{x:sum(S[x[:j]+(t,)+x[j:]]*msg[t] for t in range(2)) for x in bits(len(newQ))})
            del E[e]; del V[v]; steps['leaf']+=1
        else:
            e1,b1,W1=edge(ps[0]); e2,b2,W2=edge(ps[1])
            if e1==e2:
                scale*=sum(T[(a,b)]*W1[a][b] for a,b in bits(2))
                del E[e1]; del V[v]; steps['loop']+=1
            else:
                A=tuple(tuple(T[(a,b)] for b in range(2)) for a in range(2))
                E[nxt]=(b1,b2,mm(mm(transpose(W1),A),W2)); nxt+=1
                del E[e1];del E[e2];del V[v];steps['path']+=1
    return scale,V,E,steps


def bipartite_compile(V,E):
    """Color a spanning forest; absorb crossing transfers, subdivide others."""
    V={k:(list(ps),dict(T)) for k,(ps,T) in V.items()}
    owner={p:v for v,(ps,_) in V.items() for p in ps}; adj={v:[] for v in V}
    for a,b,_ in E.values():
        u,v=owner[a],owner[b];adj[u].append(v);adj[v].append(u)
    color={}
    for root in V:
        if root in color:continue
        color[root]=0; stack=[root]
        while stack:
            u=stack.pop()
            for v in adj[u]:
                if v not in color:color[v]=1-color[u];stack.append(v)
    ids={};extra=[];s=0
    for a,b,W in E.values():
        u,v=owner[a],owner[b]
        if color[u]!=color[v]:
            # Sum the first port bit into the first endpoint; the shared wire
            # now holds the bit at the second endpoint.
            ps,T=V[u];j=ps.index(a)
            V[u]=(ps,{x:sum(T[x[:j]+(t,)+x[j+1:]]*W[t][x[j]] for t in range(2)) for x in bits(len(ps))})
            ids[a]=ids[b]=s;s+=1
        else:
            ids[a]=s;ids[b]=s+1
            extra.append(((s,s+1),{(i,j):W[i][j] for i,j in bits(2)}));s+=2
    ports=[tuple(ids[p] for p in ps) for ps,_ in V.values()]+[p for p,_ in extra]
    tabs=[T for _,T in V.values()]+[T for _,T in extra]
    return ports,tabs,s


def rank(V,E):
    owner={p:v for v,(ps,_) in V.items() for p in ps}; parent={v:v for v in V}
    def find(v):
        while parent[v]!=v:v=parent[v]
        return v
    for a,b,_ in E.values():parent[find(owner[a])]=find(owner[b])
    return len(E)-len(V)+len({find(v) for v in V})


def bridge_count(V,E):
    owner={p:v for v,(ps,_) in V.items() for p in ps}
    # Small reference bridge finder: remove each edge and check connectivity.
    def reach(root, skip):
        seen={root}; stack=[root]
        while stack:
            u=stack.pop()
            for eid,(a,b,_) in E.items():
                if eid in skip:continue
                x,y=owner[a],owner[b]
                v=y if x==u else x if y==u else None
                if v is not None and v not in seen:seen.add(v);stack.append(v)
        return seen
    bridges={eid for eid,(a,b,_) in E.items() if owner[b] not in reach(owner[a],{eid})}
    blocks=[]; bid={}
    for v in V:
        if v not in bid:
            block=reach(v,bridges); j=len(blocks);blocks.append(block)
            for u in block:bid[u]=j
    adj=[[] for _ in blocks]; interiors=[{} for _ in blocks]
    for eid,(a,b,W) in E.items():
        i,j=bid[owner[a]],bid[owner[b]]
        if eid in bridges:
            adj[i].append((j,a,b,W));adj[j].append((i,b,a,transpose(W)))
        else:interiors[i][eid]=(a,b,W)
    seen=set()
    def eliminate_port(A,p,weights):
        v=owner[p];ps,T=A[v]; j=ps.index(p); ps=list(ps);ps.pop(j)
        A[v]=(ps,{x:sum(T[x[:j]+(t,)+x[j:]]*weights[t] for t in range(2)) for x in bits(len(ps))})
    def visit(i,parent,parent_port=None):
        seen.add(i); A={v:(list(V[v][0]),dict(V[v][1])) for v in blocks[i]}
        for j,p,q,W in adj[i]:
            if j==parent:continue
            h=visit(j,i,q)
            eliminate_port(A,p,[sum(W[a][b]*h[b] for b in range(2)) for a in range(2)])
        if parent_port is None:return graph_count(A,interiors[i])
        ans=[]
        for b in range(2):
            A2=dict(A); eliminate_port(A2,parent_port,[int(t==b) for t in range(2)])
            ans.append(graph_count(A2,interiors[i]))
        return ans
    z=1
    for i in range(len(blocks)):
        if i not in seen:z*=visit(i,-1)
    return z,len(bridges)


def random_graph(rng,n,m,weights=True):
    ps=[[] for _ in range(n)]; E={}
    for e in range(m):
        a,b=rng.randrange(n),rng.randrange(n)
        ps[a].append(2*e);ps[b].append(2*e+1)
        W=tuple(tuple(rng.randint(-2,3) for _ in range(2)) for _ in range(2)) if weights else I
        E[e]=(2*e,2*e+1,W)
    V={v:(p,{x:rng.randint(-3,5) for x in bits(len(p))}) for v,p in enumerate(ps)}
    return V,E


def cnf_network(n,clauses):
    ps=[[] for _ in range(n+len(clauses))]; E={}; e=0
    for j,C in enumerate(clauses):
        for lit in C:
            v=abs(lit)-1; ps[v].append(2*e);ps[n+j].append(2*e+1)
            E[e]=(2*e,2*e+1,I); e+=1
    V={}
    for i in range(n):
        V[i]=(ps[i],{x:int(not x or all(b==x[0] for b in x))*(2 if not x else 1) for x in bits(len(ps[i]))})
    for j,C in enumerate(clauses):
        V[n+j]=(ps[n+j],{x:int(any(b==int(lit>0) for b,lit in zip(x,C))) for x in bits(len(C))})
    return V,E


def main():
    rng=Random(20261214); result={'seed':20261214,'crt_networks':0,'crt_oracle_calls':0,'graph_reductions':0,'bridge_messages':0,'bridge_edges_tested':0,'cnf_reductions':0,'lcm_checks':0,'reduction_steps':{k:0 for k in ('isolated','leaf','path','loop')}}
    L=1
    for M in range(2,151):
        L=lcm(L,M);P=1
        for q in prime_powers(M):P*=q
        check(P==L and P*M>=2**(M-1),'LCM bound');result['lcm_checks']+=1
    for _ in range(100):
        s=rng.randrange(1,7); a=rng.randrange(1,4); b=rng.randrange(1,4); ps=[[] for _ in range(a+b)]
        for e in range(s): ps[rng.randrange(a)].append(e);ps[a+rng.randrange(b)].append(e)
        ps=[p for p in ps if p]; B=rng.choice([1,4,15,64,120]); tabs=[{x:rng.randint(-(1<<B)+1,(1<<B)-1) for x in bits(len(p))} for p in ps]
        z,calls=lifted_exact(ps,tabs,s);check(z==direct(ps,tabs,s),'signed exact CRT');result['crt_networks']+=1;result['crt_oracle_calls']+=calls
    for _ in range(180):
        V,E=random_graph(rng,rng.randrange(1,7),rng.randrange(0,7));r=rank(V,E)
        z=graph_count(V,E);zb,nb=bridge_count(V,E);check(zb==z,'bridge messages');result['bridge_messages']+=1;result['bridge_edges_tested']+=nb
        scale,W,F,st=compress(V,E)
        ps,tabs,s=bipartite_compile(W,F)
        check(scale*direct(ps,tabs,s)==z,'path/leaf/loop contraction');check(len(F)<=3*r and s<=4*r,'kernel edge/wire bound')
        for k,x in st.items():result['reduction_steps'][k]+=x
        result['graph_reductions']+=1
    for _ in range(80):
        n=rng.randrange(1,7); clauses=[]; budget=7
        for _ in range(rng.randrange(0,5)):
            k=rng.randrange(0,min(n,3,budget)+1);budget-=k
            clauses.append([v*rng.choice([-1,1]) for v in rng.sample(range(1,n+1),k)])
        V,E=cnf_network(n,clauses);scale,W,F,_=compress(V,E);ps,tabs,s=bipartite_compile(W,F)
        expected=sum(all(any(x[abs(l)-1]==int(l>0) for l in C) for C in clauses) for x in bits(n))
        check(scale*direct(ps,tabs,s)==expected,'CNF count');result['cnf_reductions']+=1
    print(json.dumps(result,indent=2,sort_keys=True))

if __name__=='__main__': main()
