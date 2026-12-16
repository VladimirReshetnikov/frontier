#!/usr/bin/env python3
"""Exploration (numerical).  LP in the six excesses sigma_e and the four numbers d_j = z_j(q_j) using
   - the older members (groupings, tangent-weighted stars),
   - four-plane relations among the 14 known normals: 6 arcs, 4 tangent planes, 4 facets of S_0,
   - optionally only the direct contacts and the facet-star relations  sum_j W_mj/G_jm = (J_m-1) n_m,
   - the contact conditions v_k, q_k in K."""
import sys, itertools, numpy as np, warnings
warnings.filterwarnings('ignore')
from scipy.optimize import linprog, minimize
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import four
EDG=four.EDG
SUB14=list(itertools.combinations(range(14),4))
def gens14(G):
    C,K=four.gens(G)
    C=np.vstack([C,-np.eye(4)]); K=np.concatenate([K,np.zeros(4)])
    return C,K
def cuts14(G,subs):
    C,K=gens14(G); S=G[0].sum(); R=C[:,1:]-C[:,0:1]; out=[]
    for T in subs:
        M=R[list(T)]
        a=np.array([(-1)**k*np.linalg.det(np.delete(M,k,0)) for k in range(4)])
        if a.min()<0: a=-a
        if a.min()<=1e-12: continue
        a=a/a.sum(); mu0=(a@C[list(T)]).mean()
        dt=abs(np.linalg.det((a[:3,None]*M[:3])))
        cs=np.zeros(6); cd=np.zeros(4); const=0
        for ak,k in zip(a,T):
            if k<6: cs[k]=ak
            if k>=10: cd[k-10]=-ak; const-=ak          # a_j (1-d_j) on the left
            const+=ak*K[k]
        out.append((cs,cd,3*dt**(1/3)-mu0*S+const,T))   # cs.sigma + cd.d >= rhs
    return out
def facet_star_subs():
    out=[]
    for m in range(4):
        arcs=[e for e,(i,j) in enumerate(EDG) if m in (i,j)]
        out.append(tuple(arcs+[10+m]))
    return out
PURE=[T for T in four.SUBS if four.is_pure(T)]
def lp(G,mode='fs',contain=True,detail=False):
    """mode: 'cp' = older members + direct contacts;  'fs' = cp + facet stars;  'all' = older members + all relations among 14 normals"""
    S=G[0].sum(); F=S*S-sum(G[i,j]*G[j,i] for (i,j) in EDG)
    subs={'cp':PURE,'fs':PURE+facet_star_subs(),'all':SUB14}[mode]
    cs=cuts14(G,subs); A=[np.concatenate([-c[0],-c[1]]) for c in cs]; b=[-c[2] for c in cs]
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
            A.append(np.concatenate([-row,np.zeros(4)])); b.append(-(Dv-F))
    A.append(np.concatenate([-np.ones(6),np.zeros(4)])); b.append(-(3*group_T(G).max()**(1/3)-F))
    nc=len(A)
    for j in range(4):
        r=np.zeros(10); r[6+j]=1; A.append(r); b.append(1-max(G[i,j] for i in range(4) if i!=j))
    if contain:
        for e,(i,j) in enumerate(EDG):
            for k in range(4):
                r=np.zeros(10); r[e]=-1; r[6+i]=G[i,j]; r[6+j]=G[j,i]
                A.append(r); b.append(-(G[i,j]*G[j,i]-(G[i,j] if k==i else 0)-(G[j,i] if k==j else 0)))
            for k in range(4):
                if k in (i,j): continue
                r=np.zeros(10); r[e]=-1; A.append(r); b.append(-(G[i,j]*G[j,i]-G[i,j]*G[k,i]-G[j,i]*G[k,j]))
        for i in range(4):
            bi=sum(1/G[k,i] for k in range(4) if k!=i)
            for k in range(4):
                r=np.zeros(10)
                for j in range(4):
                    if j!=i: r[6+j]=-1/G[i,j]
                r[6+i]=bi
                A.append(r); b.append(3-(1/G[i,k] if k!=i else -bi))
    Aeq=[np.concatenate([np.zeros(6),np.ones(4)])]; beq=[1-S]
    res=linprog(np.concatenate([np.ones(6),np.zeros(4)]),A_ub=np.array(A),b_ub=np.array(b),A_eq=np.array(Aeq),b_eq=np.array(beq),bounds=[(0,None)]*6+[(None,None)]*4,method='highs')
    if res.status!=0: return (np.inf,None,None) if detail else np.inf
    if detail:
        du=-res.ineqlin.marginals
        act=[(round(du[k],3),cs[k][3]) for k in np.argsort(-du[:len(cs)])[:10] if du[k]>1e-6]
        return F+res.fun,res.x,act
    return F+res.fun
if __name__=='__main__':
    np.set_printoptions(precision=4,suppress=True,linewidth=160)
    pts=[('uniform',np.ones((4,4))-np.eye(4)),('Gstar',np.load('new_1.npy')),('third-row min',np.load('ms4_2.npy')),('Gdagger',np.load('ms5_11.npy'))]
    for name,G in pts:
        out=[name]
        for mode in ('cp','fs','all'):
            for contain in (False,True):
                out.append('%s%s %.4f'%(mode,'+c' if contain else '',lp(G,mode,contain)))
        print('  '.join(out),flush=True)
    v,x,act=lp(pts[3][1],'all',True,True); print('Gdagger all+c: sigma',np.round(x[:6],3),'d',np.round(x[6:],3))
    for a in act: print('   dual',a[0],'planes',a[1])
