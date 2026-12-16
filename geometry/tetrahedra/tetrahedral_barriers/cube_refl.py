# The cube in the frame of [R]: for a minimal enclosing tetrahedron S_0 of the cube, normalise the centroid tetrahedron P
# to the regular one, find the symmetric positive definite B and t maximising det B with t - B P inside K, and evaluate
# H = sum_e h_K(W_e)  (the quantity bounded from below in [R]);  |K|/|P| = 6.
import numpy as np, itertools, sys
from scipy.optimize import minimize
V=0.5*np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1.]])
EDG=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
def setup(A,c):   # zeta_i(xi) = c_i + A_i.xi  barycentric coordinates of S_0 in cube coordinates xi in [0,1]^3
    Z=lambda xi: 1-3*(A@xi+c)                      # z_i
    L=np.array([sum((-3*A[i,k])*V[i] for i in range(4)) for k in range(3)]).T   # x = L xi + x0
    x0=sum((1-3*c[i])*V[i] for i in range(4))
    return L,x0
def solve(A,c,label):
    L,x0=setup(A,c); Li=np.linalg.inv(L)
    def unpack(y):
        t=y[:3]; B=np.array([[y[3],y[6],y[7]],[y[6],y[4],y[8]],[y[7],y[8],y[5]]]); return t,B
    def obj(y):
        t,B=unpack(y); w=np.linalg.eigvalsh(B)
        if w.min()<=1e-9: return 1e6
        return -np.log(w).sum()
    cons=[]
    for i in range(4):
        for k in range(3):
            cons.append({'type':'ineq','fun':lambda y,i=i,k=k: (Li@(unpack(y)[0]-unpack(y)[1]@V[i]-x0))[k]})
            cons.append({'type':'ineq','fun':lambda y,i=i,k=k: 1-(Li@(unpack(y)[0]-unpack(y)[1]@V[i]-x0))[k]})
    best=None; rng=np.random.default_rng(0)
    xc=L@np.array([.5,.5,.5])+x0
    for trial in range(12):
        y0=np.concatenate([xc,[0.2,0.2,0.2],rng.normal(0,0.02,3)])
        r=minimize(obj,y0,method='SLSQP',constraints=cons,options={'maxiter':800,'ftol':1e-13})
        if r.success and (best is None or r.fun<best.fun): best=r
    t,B=unpack(best.x); q=np.array([t-B@V[i] for i in range(4)])
    z=lambda x: 0.25+V@x
    Zq=np.array([z(q[i]) for i in range(4)])        # Zq[i][j] = z_j(q_i)
    al=[int(np.argmin(Zq[:,j])) for j in range(4)]
    G=np.array([[Zq[al[i],j]-Zq[al[j],j] if i!=j else 0 for j in range(4)] for i in range(4)])
    S=G.sum(1); n=-V
    KV=np.array([L@np.array(v,float)+x0 for v in itertools.product([0,1],repeat=3)])
    H=sum((KV@(G[i,j]*n[i]+G[j,i]*n[j])).max() for (i,j) in EDG)
    vol=abs(np.linalg.det(L)); volP=1/3
    print('%-26s det B = %.5f  eig(B) = %s  minimisers alpha = %s  S = %.4f  H = %.4f   |K|/|P| = %.3f'%(label,np.linalg.det(B),np.round(np.linalg.eigvalsh(B),4),al,S[0],H,vol/volP))
# corner tetrahedron: zeta_k = xi_k/3 (k=0,1,2), zeta_3 = 1 - sum
A=np.array([[1,0,0],[0,1,0],[0,0,1],[-1,-1,-1]])/3; c=np.array([0,0,0,1.])
solve(A,c,'corner tetrahedron')
for tau,taup in [(0,0),(0.5,0.5),(0.3,0.8),(1,0),(0.25,0.75)]:
    A=np.array([[tau,1,0],[1-tau,-1,0],[-taup,0,1],[-(1-taup),0,-1]])/3; c=np.array([0,1,taup,2-taup])/3
    solve(A,c,'S_0(%.2f,%.2f)'%(tau,taup))
