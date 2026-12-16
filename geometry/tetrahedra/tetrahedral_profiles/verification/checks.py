#!/usr/bin/env python3
"""Numerical sanity checks (floating point, not part of the proof) for the paper
   'Enclosing tetrahedra of centrally symmetric convex bodies'.
   1. volume formula / determinant formulas of the test tetrahedra;
   2. the area identity  V(K,K,P)/|P| = 3 + sum sigma(2-sigma) - sum int D'^2  on symmetric polytopes;
   3. the star tests and the twisted tests on bodies whose minimal tetrahedron is S_0 (the bodies K(s), s >= s*)."""
import itertools, numpy as np
from scipy.spatial import ConvexHull, HalfspaceIntersection
V=0.5*np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],float)
PAIRS=list(itertools.combinations(range(4),2)); rng=np.random.default_rng(7)
def hull_pts(P): return P[ConvexHull(P).vertices]
def h(P,u): return (P@u).max()
def D(P,i,j,u): return h(P,(1+u)*V[i]+V[j])-(3*u+2)/4
def sigma(P): return {e:h(P,V[e[0]]+V[e[1]])-0.5 for e in PAIRS}
def intD2(P,i,j):
    # D is piecewise linear, convex, nonincreasing: integrate D'^2 exactly from the vertices of K
    X=1-(0.25+P@V[i]); C=(0.25+P@V[i])+(0.25+P@V[j])-1          # D(u)=max(C-uX)
    us=np.unique(np.concatenate([[0.0],[(C[a]-C[b])/(X[a]-X[b]) for a in range(len(P)) for b in range(a) if abs(X[a]-X[b])>1e-12]]))
    us=us[us>=0]; tot=0.0
    for a,b in zip(us[:-1],us[1:]):
        if b-a<1e-13: continue
        s=((C-b*X).max()-(C-a*X).max())/(b-a); tot+=s*s*(b-a)
    return tot
def Phi_formula(P):
    s=sigma(P); return 3+sum(x*(2-x) for x in s.values())-sum(intD2(P,i,j) for i in range(4) for j in range(4) if i!=j)
def mixed(P):   # V(K,K,P)/|P| from the Steiner polynomial |K+tP| = |K|+3tV(K,K,P)+3t^2V(K,P,P)+t^3|P|
    vol=lambda t: ConvexHull((P[:,None,:]+t*V[None,:,:]).reshape(-1,3)).volume
    f=[vol(t) for t in (0.0,1.0,2.0,3.0)]; co=np.polyfit([0,1,2,3],f,3); return co[2]/3/(1/3), f[0]/(1/3)
def Ks(s):
    hs=[np.r_[ V[i],-0.75] for i in range(4)]+[np.r_[-V[i],-0.75] for i in range(4)]+[np.r_[-(V[i]+V[j]),-(0.5+s)] for i,j in PAIRS]
    return hull_pts(HalfspaceIntersection(np.array(hs),np.zeros(3)).intersections)
def random_symmetric(a):
    pts=[V,a-V]
    for _ in range(12):
        x=rng.normal(size=3)*0.6; pts.append([x,a-x])
    P=np.vstack(pts); hs=[np.r_[V[i],-0.75] for i in range(4)]+[np.r_[-V[i],-(0.75-V[i]@a)] for i in range(4)]
    for u in ConvexHull(P).equations: hs.append(u)
    return hull_pts(HalfspaceIntersection(np.array(hs),a/2).intersections)
print('1. determinants')
worst=0
for _ in range(1000):
    p=rng.uniform(0.2,2,3)
    for m in range(4):
        nb=[j for j in range(4) if j!=m]; U=np.array([p[r]*V[m]+V[nb[r]] for r in range(3)]); worst=max(worst,abs(2*abs(np.linalg.det(U))-abs(p.sum()-1)))
    a,b,c=rng.uniform(0,2,3); s=a+b+c; U=np.array([np.roll([s,a,b,c],i) for i in range(4)])@V; worst=max(worst,abs(2*abs(np.linalg.det(U[1:]))-4*b*(a*a+c*c)))
print('   max deviation of 2|det| from P-1 (star) and 4b(a^2+c^2) (twisted): %.2e'%worst)
print('2. area identity  Phi = V(K,K,P)/|P|')
for name,P in [('K(0.30)',Ks(0.30)),('K(0.45)',Ks(0.45))]+[('random symmetric #%d'%k,random_symmetric(rng.normal(size=3)*0.15)) for k in range(4)]:
    mv,r=mixed(P); print('   %-22s formula %.6f   Steiner polynomial %.6f   |K|/|P| = %.4f'%(name,Phi_formula(P),mv,r))
print('3. tests on K(s), s = 0.2745 (minimal tetrahedron S_0; all slacks must be >= 0)')
P=Ks(0.2745); s=sigma(P); S=sum(s.values()); Sm=[sum(v for e,v in s.items() if m in e) for m in range(4)]
w1=w2=w3=1e9
for m in range(4):
    nb=[j for j in range(4) if j!=m]
    for p in itertools.product(np.linspace(0.3,1,8),repeat=3):
        Pp=sum(p)
        if Pp<=1: continue
        lhs=sum(p[r]*D(P,nb[r],m,1/p[r]-1) for r in range(3)); rhs=3*(Pp-1)**(1/3)-1.5-Pp/2-(Pp-1)*(S/2-Sm[m]); w1=min(w1,lhs-rhs)
    for i,j in itertools.combinations(nb,2):
        w2=min(w2,(S-1-s[tuple(sorted((i,m)))]-s[tuple(sorted((j,m)))])-(2*0.2745-D(P,i,m,1)-D(P,j,m,1)))
for cyc in itertools.permutations(range(4)):
    for t in np.linspace(0.05,1,20):
        rho=np.hypot(1,t); us=(rho+1+t)/(rho-1+3*t)-1
        w3=min(w3,sum((rho-1+t)*D(P,cyc[k],cyc[(k+2)%4],us)+2*t*D(P,cyc[k],cyc[(k+3)%4],us) for k in range(4))-4*(rho-1))
    for u in np.linspace(0.5,4,15):
        w3=min(w3,sum(D(P,cyc[k],cyc[(k+1)%4],u) for k in range(4))-(3*(u*(u*u+2*u+2))**(1/3)-3*u-2))
print('   min slack: star tests %.5f   double-tilt (p=1/2) %.5f   twisted/cycle tests %.5f'%(w1,w2,w3))
