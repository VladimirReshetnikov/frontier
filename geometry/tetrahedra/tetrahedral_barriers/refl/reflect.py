#!/usr/bin/env python3
"""Exploration (numerical) in the frame of the manuscript 'An upper bound below six' ([R]):
P regular, Q = t - lambda M P, M symmetric positive definite of trace 3, p_ij = (v_j-v_i)^T M v_j,
U_ij = p_ij n_i + p_ji n_j, tau_e = h(U_e) - (p_ij+p_ji)/4 >= 0, F = 3 + sum tau_e, |K|/|P| >= F/det(M)^(1/3).
LP in tau using (a) the two tests of [R, Proposition 4], (b) the 65 partitions, (c) optionally every positive
relation among four of the ten normals U_e, -n_m."""
import sys, itertools, numpy as np, warnings
warnings.filterwarnings('ignore')
from scipy.optimize import linprog, minimize
V=0.5*np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1.]])
EDG=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
ei=lambda i,j: EDG.index((min(i,j),max(i,j)))
def pmat(M):
    p=np.zeros((4,4))
    for i in range(4):
        for j in range(4):
            if i!=j: p[i,j]=(V[j]-V[i])@M@V[j]
    return p
def set_partitions4():
    out=[]
    for lab in itertools.product(range(4),repeat=6):
        if len(set(lab))==4 and all(lab.index(k)<lab.index(k+1) for k in range(3)): out.append(lab)
    return out
P65=set_partitions4(); assert len(P65)==65
SUBS=list(itertools.combinations(range(10),4))
def red(c): return c[1:]-c[0]
def system(p,allrel):
    C=np.zeros((10,4)); K=np.zeros(10)
    for e,(i,j) in enumerate(EDG): C[e,i]=p[i,j]; C[e,j]=p[j,i]; K[e]=(p[i,j]+p[j,i])/4
    for m in range(4): C[6+m,m]=-1; K[6+m]=0.75
    A=[];b=[];tag=[]
    # (b) partitions: sum tau >= 3 det^(1/3) - 3
    best=0
    for lab in P65:
        Vg=np.zeros((4,4))
        for e in range(6): Vg[lab[e]]+=C[e]
        best=max(best,abs(np.linalg.det(np.array([red(Vg[k]) for k in range(1,4)]))))
    A.append(-np.ones(6)); b.append(-(3*best**(1/3)-3)); tag.append('partition')
    # (a) the two tests of [R]
    for m in range(4):
        o=[i for i in range(4) if i!=m]; r=[p[m,i] for i in o]; c=[p[i,m] for i in o]
        J=sum(r[k]/c[k] for k in range(3)); T=J-1
        if T<=0: continue
        row=np.zeros(6)
        for k,i in enumerate(o): row[ei(m,i)]=1/c[k]
        A.append(-row); b.append(-(3*T**(1/3)-J)); tag.append('direct%d'%m)
        D=T*c[0]*c[1]*c[2]
        i,j,k=o
        N={ei(i,j):p[j,k]*p[k,i]+p[i,k]*p[k,j]-p[i,k]*p[j,k], ei(i,k):p[k,j]*p[j,i]+p[i,j]*p[j,k]-p[i,j]*p[k,j], ei(j,k):p[k,i]*p[i,j]+p[j,i]*p[i,k]-p[j,i]*p[k,i]}
        row=np.ones(6)
        if min(N.values())>0:
            mx=max(N.values())
            for e,v in N.items(): row[e]=1-v/mx
        A.append(-row); b.append(-(3*D**(1/3)-3)); tag.append('group%d'%m)
    if allrel:
        R=C[:,1:]-C[:,0:1]
        for Tt in SUBS:
            Mx=R[list(Tt)]
            a=np.array([(-1)**k*np.linalg.det(np.delete(Mx,k,0)) for k in range(4)])
            if a.min()<0: a=-a
            if a.min()<=1e-12: continue
            a=a/a.sum(); dt=abs(np.linalg.det(a[:3,None]*Mx[:3]))
            row=np.zeros(6); const=0
            for ak,k in zip(a,Tt):
                if k<6: row[k]=ak
                const+=ak*K[k]
            A.append(-row); b.append(-(3*dt**(1/3)-const)); tag.append(Tt)
    return np.array(A),np.array(b),tag
def value(M,allrel=False,detail=False):
    p=pmat(M)
    if (p+np.eye(4)).min()<=1e-6 or np.linalg.eigvalsh(M).min()<=1e-6: return (np.inf,None,None) if detail else np.inf
    A,b,tag=system(p,allrel)
    res=linprog(np.ones(6),A_ub=A,b_ub=b,bounds=[(0,None)]*6,method='highs')
    if res.status!=0: return (np.inf,None,None) if detail else np.inf
    val=(3+res.fun)/np.linalg.det(M)**(1/3)
    if detail:
        du=-res.ineqlin.marginals; act=[(round(du[k],3),tag[k]) for k in np.argsort(-du)[:8] if du[k]>1e-6]
        return val,res.x,act
    return val
def Mof(x):
    L=np.array([[np.exp(x[0]),0,0],[x[3],np.exp(x[1]),0],[x[4],x[5],np.exp(x[2])]]); M=L@L.T
    return 3*M/np.trace(M)
if __name__=='__main__':
    np.set_printoptions(precision=4,suppress=True,linewidth=150)
    t0=1.44093026409; M=np.diag([1,1,t0]); M=3*M/np.trace(M)
    for allrel in (False,True):
        v,x,act=value(M,allrel,True); print('diagonal shape t0: all relations' if allrel else 'diagonal shape t0: tests of [R]',' value %.6f'%v,' tau',np.round(x,4)); [print('    ',a) for a in act]
    for name,M in [('identity',np.eye(3)),('diag(1,1.2,1.6)',3*np.diag([1,1.2,1.6])/3.8)]:
        print(name,'tests of [R] %.5f'%value(M,False),' all relations %.5f'%value(M,True))
    if len(sys.argv)>1:
        n=int(sys.argv[1]); allrel=bool(int(sys.argv[2])); rng=np.random.default_rng(int(sys.argv[3])); best=(9,None)
        for t in range(n):
            x0=np.concatenate([rng.normal(0,0.25,3),rng.normal(0,0.15,3)])
            r=minimize(lambda x: value(Mof(x),allrel),x0,method='Nelder-Mead',options={'xatol':1e-7,'fatol':1e-9,'maxiter':3000,'maxfev':3000})
            if r.fun<best[0]: best=(r.fun,r.x)
            print(t,'value %.6f'%r.fun,' best %.6f'%best[0],flush=True)
        M=Mof(best[1]); print('minimizer M ='); print(M); print('eigenvalues',np.linalg.eigvalsh(M)); print('p ='); print(pmat(M))
        v,x,act=value(M,allrel,True); print('tau',np.round(x,4)); [print('    ',a) for a in act]
