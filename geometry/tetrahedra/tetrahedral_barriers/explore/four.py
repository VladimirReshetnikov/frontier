#!/usr/bin/env python3
"""Exploration (numerical).  LP over the six excesses using every tetrahedron bounded by four of the ten
known planes (six arc planes, four tangent planes), optionally together with the older members."""
import sys, itertools, numpy as np, warnings
warnings.filterwarnings('ignore')
from scipy.optimize import linprog, minimize
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
EDG=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
SUBS=list(itertools.combinations(range(10),4))
def gens(G):
    """coefficient vectors c (on n_0..n_3) of the ten generators, and sum_j c_j G_{i(k),j}"""
    C=np.zeros((10,4)); K=np.zeros(10)
    for e,(i,j) in enumerate(EDG):
        C[e,i]=G[i,j]; C[e,j]=G[j,i]; K[e]=G[i,j]*G[j,i]
    for i in range(4):
        for j in range(4):
            if j!=i: C[6+i,j]=-1/G[i,j]; C[6+i,i]+=1/G[j,i]
        K[6+i]=-3
    return C,K
PURE=None
def is_pure(T):
    tans=[k for k in T if k>=6]
    if len(tans)!=1: return False
    m=tans[0]-6
    return all(m not in EDG[k] for k in T if k<6)
def cuts(G):
    """list of (a_e (6), rhs):  sum_e a_e sigma_e >= rhs"""
    C,K=gens(G); S=G[0].sum(); R=C[:,1:]-C[:,0:1]   # reduced coords
    out=[]
    for T in (PURE if PURE is not None else SUBS):
        M=R[list(T)]                      # 4x3
        a=np.array([(-1)**k*np.linalg.det(np.delete(M,k,0)) for k in range(4)])
        if a.min()<0: a=-a
        if a.min()<=1e-12: continue
        a=a/a.sum()
        mu=(a@C[list(T)])                 # should be constant vector
        mu0=mu.mean()
        dt=abs(np.linalg.det((a[:3,None]*M[:3])))
        coef=np.zeros(6); const=0
        for ak,k in zip(a,T):
            if k<6: coef[k]=ak
            const+=ak*K[k]
        rhs=3*dt**(1/3)-mu0*S+const
        out.append((coef,rhs,T))
    return out
def lp_four(G,extra=True,detail=False):
    S=G[0].sum(); F=S*S-sum(G[i,j]*G[j,i] for (i,j) in EDG)
    cs=cuts(G); A=[-c[0] for c in cs]; b=[-c[1] for c in cs]
    if extra:
        from model3 import Dnew, ell
        from model import Tm
        from groups65 import group_T
        L=ell(G)
        for m in range(4):
            js=[j for j in range(4) if j!=m]; Mx=max(L[m,j] for j in js)
            if Mx<=0: continue
            for Dv in (3*Tm(G,m)**(1/3), Dnew(G,L,m)[0]):
                row=np.ones(6)
                for j in js: row[EDG.index((min(m,j),max(m,j)))]-=L[m,j]/Mx
                A.append(-row); b.append(-(Dv-F))
        A.append(-np.ones(6)); b.append(-(3*group_T(G).max()**(1/3)-F))
    res=linprog(np.ones(6),A_ub=np.array(A),b_ub=np.array(b),bounds=[(0,None)]*6,method='highs')
    if detail:
        du=-res.ineqlin.marginals
        act=[(round(du[k],3),cs[k][2],np.round(cs[k][0],3)) for k in np.argsort(-du[:len(cs)])[:8] if du[k]>1e-6]
        return F+res.fun,res.x,act
    return F+res.fun
if __name__=='__main__':
    np.set_printoptions(precision=4,suppress=True,linewidth=160)
    for name,G in [('uniform',np.ones((4,4))-np.eye(4)),('Gstar',np.load('new_1.npy')),('ms_0_1',np.load('ms_0_1.npy')),('ms_1_2',np.load('ms_1_2.npy'))]:
        v,x,act=lp_four(G,extra=False,detail=True)
        print(name,'four-plane only %.4f'%v,' with old members %.4f'%lp_four(G,extra=True),' sigma',np.round(x,3))
        for a in act: print('     dual',a[0],'planes',a[1],'coef',a[2])
