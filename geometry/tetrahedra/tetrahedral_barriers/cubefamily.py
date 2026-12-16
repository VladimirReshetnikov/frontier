# The cube [0,1]^3 has minimal enclosing tetrahedra that are not corner tetrahedra (edge-type position of
# Lassak's extremal parallelepiped).  For such a tetrahedron the gap matrix is not uniform.  This script
# computes the product maximizer numerically and tests H <= r = 6 and the relation-weighted corner inequality
# (with the tangent plane, i.e. theta > 0) on a genuine configuration.
import numpy as np, itertools, sys
from scipy.optimize import minimize
tau,taup=float(sys.argv[1]),float(sys.argv[2])
# zeta_i(xi) = c_i + a_i.xi  (barycentric coordinates of S0), z_i = 1 - 3 zeta_i
A=np.array([[tau,1,0],[1-tau,-1,0],[-taup,0,1],[-(1-taup),0,-1]])/3; c=np.array([0,1,taup,2-taup])/3
# vertices of S0: zeta_i = 1, others 0
M=np.vstack([np.hstack([A,c[:,None]])[:3], ])
verts=[]
for i in range(4):
    idx=[j for j in range(4) if j!=i]
    verts.append(np.linalg.solve(A[idx],-c[idx]))
verts=np.array(verts); vol=abs(np.linalg.det(verts[1:]-verts[0]))/6
V=np.array(list(itertools.product([0,1],repeat=3)),float)
assert (V@A.T+c).min()>-1e-12
print('tau,tau\' =',tau,taup,' volume of S0 =',vol,'(9/2 = minimal)')
def z(p): return 1-3*(A@p+c)
n=3*A                      # n_i = -grad z_i
def Gmat(q):
    Z=np.array([z(p) for p in q]); G=np.zeros((4,4))
    for i in range(4):
        for j in range(4):
            if i!=j: G[i,j]=Z[i,j]-Z[j,j]
    return G
def obj(u):
    G=Gmat(u.reshape(4,3)); g=G+np.eye(4)
    if g.min()<=1e-9: return 1e3
    return -np.log(g).sum()
rng=np.random.default_rng(1); best=None
for t in range(40):
    u0=rng.uniform(0,1,12)
    r=minimize(obj,u0,method='L-BFGS-B',bounds=[(0,1)]*12,options={'maxiter':5000,'ftol':1e-15,'gtol':1e-12})
    if best is None or r.fun<best.fun: best=r
q=best.x.reshape(4,3); G=Gmat(q); S=G.sum(1)
np.set_printoptions(precision=4,suppress=True)
print('log product',-best.fun); print('q =',q.round(4).tolist()); print('G ='); print(G); print('row sums',S)
def W(i,j): return G[i,j]*n[i]+G[j,i]*n[j]
def h(w): return (V@w).max()
sig={}; H=0
for i in range(4):
    for j in range(i+1,4):
        w=W(i,j); H+=h(w); sig[(i,j)]=sig[(j,i)]=h(w)-w@q[i]
F=S[0]**2-sum(G[i,j]*G[j,i] for i in range(4) for j in range(i+1,4))
print('formula 5+|tau-tau\'|+|tau+tau\'-1| =',5+abs(tau-taup)+abs(tau+taup-1),'  H - formula =',H-(5+abs(tau-taup)+abs(tau+taup-1)))
print('S =',S[0],' F =',F,' H =',H,' (r = 6)   excesses:',{k:round(v,4) for k,v in sig.items() if k[0]<k[1]})
# tangent forms: h_K(nu_i) = nu_i.q_i ?
for i in range(4):
    b=sum(1/G[j,i] for j in range(4) if j!=i); nu=b*n[i]-sum(n[j]/G[i,j] for j in range(4) if j!=i)
    print(' tangent at',i,': h_K(nu) - nu.q =',round(h(nu)-nu@q[i],9))
def detn(co): return np.linalg.det(np.array([[A_[k+1]-A_[0] for k in range(3)] for A_ in co]))
OTH=[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]
def corner(m,a):
    t3=OTH[m]; al=np.array(a)-1
    r=[G[m,t] for t in t3]; cc=[G[t,m] for t in t3]
    kap=[sum(al[qq]*G[t3[t],t3[3-t-qq]] for qq in range(3) if qq!=t) for t in range(3)]
    J=sum(r[u]/cc[u] for u in range(3)); lam=sum(r[u]/cc[u]*kap[u] for u in range(3))/(J-1)
    x=np.array([1+(lam-kap[t])/cc[t] for t in range(3)])
    N=[1+r[t]/cc[t]+sum((2*r[t]-r[a_])/cc[a_] for a_ in range(3) if a_!=t) for t in range(3)]
    ell=np.array([N[t]/(r[t]*cc[t])/(J-1) for t in range(3)])
    if x.min()<0 or ell.min()<=0: return None
    th=(x/ell).min()
    arcs=[(t3[1],t3[2]),(t3[0],t3[2]),(t3[0],t3[1])]
    co=[]
    for t,(u,w) in enumerate(arcs):
        v=np.zeros(4); v[u]=a[t]*G[u,w]; v[w]=a[t]*G[w,u]; co.append(v)
    C=sum(a[t]*(G[u,w]*G[m,u]+G[w,u]*G[m,w]-G[u,w]*G[w,u]) for t,(u,w) in enumerate(arcs))
    lhs=sum(a[t]*sig[arcs[t]] for t in range(3))+sum((x[u]-th*ell[u])*sig[(m,t3[u])] for u in range(3))
    return lhs-(3*abs(detn(co))**(1/3)-C), x, th*ell
worst=1e9
for m in range(4):
    j,k,l=OTH[m]
    Mx=np.array([[0,G[j,l],G[j,k]],[G[k,l],0,G[k,j]],[G[l,k],G[l,j],0]]); bm=sum(1/G[t,m] for t in OTH[m])
    a=np.linalg.solve(Mx,[bm+1/G[m,j],bm+1/G[m,k],bm+1/G[m,l]])
    if a.min()>0:
        a=a/a.max(); res=corner(m,a)
        print(' pure tangent corner at',m,': a =',a.round(4),' slack =',None if res is None else round(res[0],6))
        if res is not None: worst=min(worst,res[0])
    for _ in range(300):
        res=corner(m,rng.uniform(0.2,1,3))
        if res is not None: worst=min(worst,res[0])
print('smallest slack of the relation-weighted corner inequality over all trials:',worst)
# facet stars:  sum_j sigma_mj/G_jm >= 3 (J_m-1)^(1/3) - (J_m-1)(1-d_m),  d_m = z_m(q_m)
for m in range(4):
    J=sum(G[m,j]/G[j,m] for j in OTH[m]); dm=z(q[m])[m]
    lhs=sum(sig[(m,j)]/G[j,m] for j in OTH[m]); rhs=3*(J-1)**(1/3)-(J-1)*(1-dm)
    print(' facet star at',m,': d_m = %.4f'%dm,' left %.4f  right %.4f  slack %.4f'%(lhs,rhs,lhs-rhs))
