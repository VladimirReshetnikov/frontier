# numerical test of the relation-weighted corner on the cube K=[-1,1]^3 with arbitrary points q_i (theta = 0 version)
import numpy as np
rng=np.random.default_rng(7)
n=np.array([[.5,0,0],[0,.5,0],[0,0,.5],[-.5,-.5,-.5]])
def z(p): return np.array([(1-p[0])/2,(1-p[1])/2,(1-p[2])/2,(p.sum()-1)/2])
def detn(Acoef): # rows: coefficient vectors (4) of three vectors
    M=np.array([[A[k+1]-A[0] for k in range(3)] for A in Acoef]); return np.linalg.det(M)
OTH=[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]
cnt=0; worst=1e9; maxid=0
while cnt<15000:
    q=rng.uniform(-1,1,(4,3))
    Z=np.array([z(p) for p in q]); G=np.zeros((4,4))
    for i in range(4):
        for j in range(4):
            if i!=j: G[i,j]=Z[i,j]-Z[j,j]
    if (G+np.eye(4)).min()<=0.02: continue
    S=G.sum(1); assert np.allclose(S,S[0])
    def W(i,j): return G[i,j]*n[i]+G[j,i]*n[j]
    def sig(i,j): w=W(i,j); return np.abs(w).sum()-w@q[i]
    m=rng.integers(4); tau=OTH[m]
    a=rng.uniform(0.3,1,3)
    al=a-1
    r=[G[m,t] for t in tau]; c=[G[t,m] for t in tau]
    kap=[sum(al[qq]*G[tau[t],tau[3-t-qq]] for qq in range(3) if qq!=t) for t in range(3)]
    Q=sum(r[u]/c[u] for u in range(3))-1
    lam=sum(r[u]/c[u]*kap[u] for u in range(3))/Q
    x=[1+(lam-kap[t])/c[t] for t in range(3)]
    arcs=[(tau[1],tau[2]),(tau[0],tau[2]),(tau[0],tau[1])]
    V3=-sum(a[t]*W(*arcs[t]) for t in range(3))
    V3b=sum(x[u]*W(m,tau[u]) for u in range(3))
    maxid=max(maxid,np.abs(V3-V3b).max())
    # constant
    C=sum(a[t]*(G[u,w]*G[m,u]+G[w,u]*G[m,w]-G[u,w]*G[w,u]) for t,(u,w) in enumerate(arcs))
    Cb=sum(a[t]*(W(*arcs[t])@q[arcs[t][0]]) for t in range(3))+V3@q[m]
    maxid=max(maxid,abs(C-Cb))
    if min(x)<0: continue
    # determinant of the three weighted triangle arcs in n-coordinates
    co=[]
    for t,(u,w) in enumerate(arcs):
        A=np.zeros(4); A[u]=a[t]*G[u,w]; A[w]=a[t]*G[w,u]; co.append(A)
    lhs=sum(a[t]*sig(*arcs[t]) for t in range(3))+sum(x[u]*sig(m,tau[u]) for u in range(3))
    rhs=3*abs(detn(co))**(1/3)-C
    worst=min(worst,lhs-rhs); cnt+=1
print('tested',cnt,'configurations; max identity error',maxid,'; min(lhs-rhs)',worst)
