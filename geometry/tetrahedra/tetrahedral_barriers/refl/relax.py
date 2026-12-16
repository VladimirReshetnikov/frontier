# Complete relaxation at a diagonal shape in the frame of [R]:  K'' = S_0 cap box, where the box is given by the six
# support values of the arcs (which are +- coordinate directions).  Minimise F over boxes such that the minimal
# enclosing tetrahedron of K'' still has volume 27|P| = 9 (numerical oracle), by cutting planes in the six widths.
import numpy as np, itertools, sys
from scipy.spatial import HalfspaceIntersection, ConvexHull
from scipy.optimize import minimize, linprog
V=0.5*np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1.]])
def body(hm,hp):   # x_k in [-hm_k, hp_k]
    hs=[np.r_[V[i],-0.75] for i in range(4)]
    for k in range(3):
        e=np.zeros(3); e[k]=1; hs.append(np.r_[e,-hp[k]]); hs.append(np.r_[-e,-hm[k]])
    P=HalfspaceIntersection(np.array(hs),np.zeros(3)).intersections
    hull=ConvexHull(P); return P[hull.vertices],hull.volume
def tetvol(par,P):
    U=par.reshape(4,3); nrm=np.linalg.norm(U,axis=1)
    if nrm.min()<1e-9: return 1e9
    U=U/nrm[:,None]; w=np.linalg.svd(U.T)[2][-1]
    if w.sum()<0: w=-w
    if w.min()<=1e-9: return 1e9
    h=(P@U.T).max(axis=0); d=abs(np.linalg.det(U[:3]*w[:3,None]))
    if d<1e-12: return 1e9
    return (w@h)**3/(6*d)
def oracle(P,rng,seeds,starts):
    best=(1e9,None)
    for x0 in seeds+[(-V).ravel()]+[rng.normal(size=12) for _ in range(starts)]:
        r=minimize(tetvol,x0,args=(P,),method='Nelder-Mead',options={'xatol':1e-9,'fatol':1e-12,'maxiter':6000,'maxfev':6000})
        r=minimize(tetvol,r.x,args=(P,),method='Nelder-Mead',options={'xatol':1e-10,'fatol':1e-13,'maxiter':6000,'maxfev':6000})
        if r.fun<best[0]: best=(r.fun,r.x)
    return best
def run(u,v,w,starts=14,iters=40,seed=0,verbose=True):
    s=3/(u+v+w); u,v,w=u*s,v*s,w*s; delta=u*v*w
    coef=np.array([(v+w)/2,(u+w)/2,(u+v)/2])       # coefficient of the arcs along axis 1,2,3
    # variables: hm_k, hp_k (6), each >= 1/2 ;  F = sum_k coef_k (hm_k+hp_k)
    c=np.concatenate([coef,coef]); A=[];b=[]; rng=np.random.default_rng(seed); seeds=[]
    for it in range(iters):
        res=linprog(c,A_ub=np.array(A) if A else None,b_ub=np.array(b) if b else None,bounds=[(0.5,1.5)]*6,method='highs')
        hm,hp=res.x[:3],res.x[3:]; F=res.fun
        P,vol=body(hm,hp); val,x=oracle(P,rng,seeds,starts)
        if verbose: print(' it',it,'F/delta^(1/3) = %.5f'%(F/delta**(1/3)),'hm',np.round(hm,4),'hp',np.round(hp,4),'min tetra / |P| = %.4f'%(val*3),'|K\'\'|/|P| = %.3f'%(vol*3),flush=True)
        if val*3>=27*(1-2e-6): break
        seeds=[x]+seeds[:5]
        # cut: the tetrahedron x has normals U_k (unit) with weights w; its supports must satisfy (w.h)^3/(6 d) >= 9
        U=x.reshape(4,3); U=U/np.linalg.norm(U,axis=1)[:,None]; wv=np.linalg.svd(U.T)[2][-1]
        if wv.sum()<0: wv=-wv
        d=abs(np.linalg.det(U[:3]*wv[:3,None])); need=(54*d)**(1/3)
        # h_K(U_k) <= min over decompositions; use the vertex of K'' attaining it to linearise: h = max_vertices U.x, each vertex
        # of K'' is an intersection of three planes; bound h(U_k) by the LP dual on the known planes (S_0 facets and box)
        row=np.zeros(6); const=0
        planes=[(V[i],0.75,None) for i in range(4)]
        for k in range(3):
            e=np.zeros(3); e[k]=1; planes.append((e,None,3+k)); planes.append((-e,None,k))
        for k in range(4):
            # minimise sum lam_j rhs_j  s.t. sum lam_j n_j = U_k, lam >= 0   (rhs of box planes taken at the current values)
            Aeq=np.array([pl[0] for pl in planes]).T; rhs=np.array([pl[1] if pl[2] is None else res.x[pl[2]] for pl in planes])
            lp=linprog(rhs,A_eq=Aeq,b_eq=U[k],bounds=[(0,None)]*len(planes),method='highs')
            for lam,pl in zip(lp.x,planes):
                if pl[2] is None: const+=wv[k]*lam*pl[1]
                else: row[pl[2]]+=wv[k]*lam
        A.append(-row); b.append(const-need)
    return F/delta**(1/3)
if __name__=='__main__':
    t=float(sys.argv[1]) if len(sys.argv)>1 else 1.44093026409
    print('diagonal shape (1,1,%.4f): complete relaxation value'%t, run(1,1,t))
