# The body K(s) = { -1/2 <= z_i <= 1,  z_i + z_j >= -s }  in barycentric coordinates of P = conv{0,e1,e2,e3}.
# Numerical search for its minimum-volume enclosing tetrahedron (multistart Nelder-Mead over four normals).
import numpy as np, itertools, sys
from scipy.spatial import HalfspaceIntersection, ConvexHull
from scipy.optimize import minimize
def zrows():   # z_i(x) = c_i + a_i.x
    A=np.array([[-1,-1,-1],[1,0,0],[0,1,0],[0,0,1.]]); c=np.array([1,0,0,0.]); return A,c
def body(s):
    A,c=zrows(); hs=[]
    for i in range(4):
        hs.append(np.r_[A[i],c[i]-1])          # z_i <= 1
        hs.append(np.r_[-A[i],-c[i]-0.5])      # z_i >= -1/2
    for i,j in itertools.combinations(range(4),2):
        hs.append(np.r_[-(A[i]+A[j]),-(c[i]+c[j])-s])   # z_i+z_j >= -s
    hs=np.array(hs); V=HalfspaceIntersection(hs,np.array([.25,.25,.25])).intersections
    hull=ConvexHull(V); return V[hull.vertices],hull.volume
def tetvol(par,V):
    U=par.reshape(4,3); nrm=np.linalg.norm(U,axis=1)
    if nrm.min()<1e-9: return 1e9
    U=U/nrm[:,None]
    # positive null vector of U^T
    w=np.linalg.svd(U.T)[2][-1]
    if w.sum()<0: w=-w
    if w.min()<=1e-9: return 1e9
    h=(V@U.T).max(axis=0)
    d=abs(np.linalg.det(U[:3]*w[:3,None]))
    if d<1e-12: return 1e9
    return (w@h)**3/(6*d)
rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 1)
for s in [float(x) for x in sys.argv[1].split(',')]:
    V,vol=body(s); best=1e9; bestU=None
    A,_=zrows()
    starts=[(-A).ravel()]+[rng.normal(size=12) for _ in range(int(sys.argv[3]) if len(sys.argv)>3 else 60)]
    for x0 in starts:
        r=minimize(tetvol,x0,args=(V,),method='Nelder-Mead',options={'xatol':1e-10,'fatol':1e-13,'maxiter':20000,'maxfev':20000})
        r=minimize(tetvol,r.x,args=(V,),method='Nelder-Mead',options={'xatol':1e-11,'fatol':1e-14,'maxiter':20000,'maxfev':20000})
        if r.fun<best: best=r.fun; bestU=r.x
    print('s=%.4f  vertices %d  |K|/|P| = %.6f   S0 volume/|P| = 27   best tetrahedron found/|P| = %.6f   H = 3+6s = %.4f   27|P|/|K| = %.4f'%(s,len(V),vol*6,best*6,3+6*s,27/(vol*6)),flush=True)
