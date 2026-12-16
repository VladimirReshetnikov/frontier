#!/usr/bin/env python3
"""Exploration (numerical): would the first-order conditions of the determinant maximisation help in the frame of [R]?
At a shape M we add the four supporting functionals w_i = -M^{-1} v_i (skew part Omega = 0, lambda = det(M)^(-1/3)),
whose supports are attained at q_i = t - lambda M v_i, and use all positive relations among four of the 14 normals
(6 arcs, 4 facets, 4 tangent forms) plus the contact conditions q_k in K.  Unknowns: tau (6) and t (3)."""
import sys, itertools, numpy as np, warnings
warnings.filterwarnings('ignore')
from scipy.optimize import linprog
import reflect as R
V=R.V; EDG=R.EDG
def value(M,use_tan=True):
    p=R.pmat(M); delta=np.linalg.det(M); lam=delta**(-1/3); Mi=np.linalg.inv(M)
    # generators as vectors in R^3 with support = const + coef_tau . tau + coef_t . t
    gens=[]
    for e,(i,j) in enumerate(EDG):
        ct=np.zeros(6); ct[e]=1; gens.append((-(p[i,j]*V[i]+p[j,i]*V[j]),(p[i,j]+p[j,i])/4,ct,np.zeros(3)))
    for m in range(4): gens.append((V[m],0.75,np.zeros(6),np.zeros(3)))
    if use_tan:
        for i in range(4):
            w=-Mi@V[i]; gens.append((w,0.75*lam,np.zeros(6),w))      # h(w_i) = w_i.q_i = w_i.t + lam * 3/4
    A=[];b=[]
    for T in itertools.combinations(range(len(gens)),4):
        W=np.array([gens[k][0] for k in T])
        a=np.array([(-1)**k*np.linalg.det(np.delete(W,k,0)) for k in range(4)])
        if a.min()<0: a=-a
        if a.min()<=1e-12: continue
        a=a/a.sum(); dt=abs(np.linalg.det(a[:3,None]*W[:3]))
        # volume condition:  (sum a_k h_k)^3 / (6 dt) >= 27 |P| = 9   <=>  sum a_k h_k >= (54 dt)^(1/3)
        row=np.zeros(9); const=0
        for ak,k in zip(a,T): const+=ak*gens[k][1]; row[:6]+=ak*gens[k][2]; row[6:]+=ak*gens[k][3]
        A.append(-row); b.append(const-(54*dt)**(1/3))
    # contact conditions: q_k = t - lam M v_k inside every arc plane and facet
    for k in range(4):
        for g in gens[:10]:
            row=np.zeros(9); row[6:]=g[0]; row[:6]=-g[2]
            A.append(row); b.append(g[1]+lam*g[0]@M@V[k])
    R65=R.system(p,False)
    for a_,b_ in zip(R65[0],R65[1]): A.append(np.concatenate([a_,np.zeros(3)])); b.append(b_)
    res=linprog(np.concatenate([np.ones(6),np.zeros(3)]),A_ub=np.array(A),b_ub=np.array(b),bounds=[(0,None)]*6+[(None,None)]*3,method='highs')
    return (3+res.fun)/delta**(1/3) if res.status==0 else None, res.x if res.status==0 else None
if __name__=='__main__':
    np.set_printoptions(precision=4,suppress=True,linewidth=150)
    for name,d in [('t0',[1,1,1.44093026409]),('identity',[1,1,1]),('(1,1.2,1.6)',[1,1.2,1.6])]:
        M=np.diag(d); M=3*M/np.trace(M)
        v0,_=value(M,False); v1,x=value(M,True)
        print('diag',name,': arcs+facets (four-plane relations, contact) %.5f'%v0,'  with tangent forms (Omega=0) %.5f'%v1,' tau',np.round(x[:6],3),'t',np.round(x[6:],3))
