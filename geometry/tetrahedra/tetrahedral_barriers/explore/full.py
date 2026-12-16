#!/usr/bin/env python3
"""Exploration (numerical, not a proof).  Complete relaxation at a fixed gap matrix G:
minimise H = F + sum sigma over offsets d (z_j(q_j)) and excesses sigma such that the polytope
  K'' = {z_j<=1} cap {arc planes with excess sigma_e} cap {tangent planes at q_i}
contains the q_i and v_k and has no enclosing tetrahedron of volume < 27|P|.
Cutting planes; the oracle is a multistart search for a small enclosing tetrahedron."""
import sys, itertools, numpy as np, warnings
warnings.filterwarnings('ignore')
from scipy.optimize import linprog, minimize
EDG=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
def red(c,beta):
    """sum_j c_j z_j <= beta  ->  a.y <= b  in y=(z1,z2,z3)"""
    return np.array([c[1]-c[0],c[2]-c[0],c[3]-c[0]]), beta-c[0]
def facets(G,d,sig,useS0=True):
    """returns list of (a, b, (b0, coef_d[4], coef_sig[6])) with b = b0 + coef_d.d + coef_sig.sig"""
    out=[]
    if useS0:
        for j in range(4):
            c=np.zeros(4); c[j]=1; a,b=red(c,1.0); out.append((a,b,(b,np.zeros(4),np.zeros(6)),('S0',j)))
    for e,(i,j) in enumerate(EDG):
        c=np.zeros(4); c[i]=-G[i,j]; c[j]=-G[j,i]
        b0=-G[i,j]*G[j,i]; cd=np.zeros(4); cd[i]=-G[i,j]; cd[j]=-G[j,i]; cs=np.zeros(6); cs[e]=1
        a,b=red(c,b0+cd@d+cs@sig); a0,bb0=red(c,b0)
        out.append((a,b,(bb0,cd,cs),('arc',e)))
    for i in range(4):
        c=np.zeros(4); cd=np.zeros(4); bi=sum(1/G[k,i] for k in range(4) if k!=i)
        for j in range(4):
            if j!=i: c[j]=1/G[i,j]; cd[j]=1/G[i,j]
        c[i]=-bi; cd[i]=-bi
        a,b=red(c,3+cd@d); a0,bb0=red(c,3.0)
        out.append((a,b,(bb0,cd,np.zeros(6)),('tan',i)))
    return out
def vertices(fac):
    A=np.array([f[0] for f in fac]); b=np.array([f[1] for f in fac]); V=[]
    for tr in itertools.combinations(range(len(fac)),3):
        M=A[list(tr)]
        if abs(np.linalg.det(M))<1e-10: continue
        y=np.linalg.solve(M,b[list(tr)])
        if (A@y<=b+1e-8).all(): V.append(y)
    return np.array(V)
def tet_ratio(x,V):
    a=x.reshape(3,3); a4=-a.sum(0)
    dt=abs(np.linalg.det(a))
    if dt<1e-12: return 1e9
    h=(V@a.T).max(0).sum()+(V@a4).max()
    return h**3/dt
def oracle(V,rng,seeds,starts=40):
    best=None
    cand=list(seeds)
    for t in range(starts):
        cand.append(rng.normal(size=9))
    for x0 in cand:
        r=minimize(tet_ratio,x0,args=(V,),method='Nelder-Mead',options={'maxiter':3000,'xatol':1e-9,'fatol':1e-11})
        r=minimize(tet_ratio,r.x,args=(V,),method='Nelder-Mead',options={'maxiter':3000,'xatol':1e-10,'fatol':1e-12})
        if best is None or r.fun<best.fun: best=r
    return best.fun,best.x
def decomposition(w,fac):
    """min sum lam_f b_f  s.t. sum lam_f a_f = w, lam>=0"""
    A=np.array([f[0] for f in fac]).T; b=np.array([f[1] for f in fac])
    res=linprog(b,A_eq=A,b_eq=w,bounds=[(0,None)]*len(fac),method='highs')
    return res.x,res.fun
def solve(G,useS0=True,verbose=False,iters=60,seed=0,fixd=None,contain=True,starts=40):
    rng=np.random.default_rng(seed)
    S=G[0].sum(); F=S*S-sum(G[i,j]*G[j,i] for (i,j) in EDG)
    # variables: d(4), sig(6)
    A_ub=[];b_ub=[]
    def add(cd,cs,rhs):   # cd.d + cs.sig <= rhs
        A_ub.append(np.concatenate([cd,cs])); b_ub.append(rhs)
    for j in range(4):
        cd=np.zeros(4); cd[j]=1; add(cd,np.zeros(6),1-max(G[i,j] for i in range(4) if i!=j))   # z_j(q_i)<=1
        add(-cd,np.zeros(6),2.0)                                                                 # d_j >= -2
    for e,(i,j) in enumerate(EDG):
        if not contain: break
        cs=np.zeros(6); cs[e]=-1
        for k in range(4):                # v_k inside arc plane: G_ij d_i + G_ji d_j + G_ij G_ji - [k=i]G_ij - [k=j]G_ji <= sig
            cd=np.zeros(4); cd[i]=G[i,j]; cd[j]=G[j,i]
            add(cd,cs,-(G[i,j]*G[j,i]-(G[i,j] if k==i else 0)-(G[j,i] if k==j else 0)))
        for k in range(4):                # q_k inside arc plane
            if k in (i,j): continue
            add(np.zeros(4),cs,-(G[i,j]*G[j,i]-G[i,j]*G[k,i]-G[j,i]*G[k,j]))
    for i in range(4):                    # v_k inside tangent plane at q_i
        if not contain: break
        bi=sum(1/G[k,i] for k in range(4) if k!=i)
        for k in range(4):
            cd=np.zeros(4)
            for j in range(4):
                if j!=i: cd[j]=-1/G[i,j]
            cd[i]=bi
            const=(1/G[i,k] if k!=i else -bi)
            add(cd,np.zeros(6),3-const)
    Aeq=[np.concatenate([np.ones(4),np.zeros(6)])]; beq=[1-S]
    if fixd is not None:
        for j in range(3):
            row=np.zeros(10); row[j]=1; Aeq.append(row); beq.append(fixd[j])
    cobj=np.concatenate([np.zeros(4),np.ones(6)])
    bnds=[(None,None)]*4+[(0,None)]*6
    seeds=[]; H=None; cutinfo=[]; ncont=len(A_ub)
    for it in range(iters):
        res=linprog(cobj,A_ub=np.array(A_ub),b_ub=np.array(b_ub),A_eq=np.array(Aeq),b_eq=np.array(beq),bounds=bnds,method='highs')
        if res.status!=0: return None
        d=res.x[:4]; sig=res.x[4:]; H=F+res.fun
        fac=facets(G,d,sig,useS0); V=vertices(fac)
        ratio,x=oracle(V,rng,seeds,starts)
        if verbose: print(' it',it,'H %.5f'%H,'d',np.round(d,3),'sig',np.round(sig,3),'min tetra ratio %.4f'%ratio,flush=True)
        if ratio>=27*(1-2e-6): break
        seeds=[x]+seeds[:6]
        a=x.reshape(3,3); ws=[a[0],a[1],a[2],-a.sum(0)]
        dt=abs(np.linalg.det(a))
        cd=np.zeros(4); cs=np.zeros(6); c0=0; info=[]
        for w in ws:
            lam,val=decomposition(w,fac)
            info.append([(f[3],round(float(l),4)) for l,f in zip(lam,fac) if l>1e-9])
            for l,f in zip(lam,fac):
                if l>1e-12: c0+=l*f[2][0]; cd+=l*f[2][1]; cs+=l*f[2][2]
        # c0 + cd.d + cs.sig >= 3 dt^(1/3)
        add(-cd,-cs,c0-3*dt**(1/3)); cutinfo.append((info,cs.copy(),cd.copy(),3*dt**(1/3)-c0))
    try:
        duals=-res.ineqlin.marginals[ncont:]
    except Exception:
        duals=None
    return H,d,sig,cutinfo,duals
if __name__=='__main__':
    np.set_printoptions(precision=4,suppress=True,linewidth=150)
    G=np.ones((4,4))-np.eye(4)
    for name,G in [('uniform',G),('Gstar',np.load('new_1.npy'))]:
        print(name)
        for us in (False,True):
            r=solve(G,useS0=us,verbose=(len(sys.argv)>1))
            print('  with S0 facets' if us else '  without S0 facets', None if r is None else (round(r[0],4),np.round(r[1],3),np.round(r[2],3)))
