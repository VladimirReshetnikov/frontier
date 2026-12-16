"""Numerical illustration of the general leading coefficient. Requires NumPy."""
from itertools import product
import numpy as np

def calc(m,rho):
 N=m+1
 t=(2*np.arange(m//2+1)+(m%2))*np.pi/N
 x=t*t; c=np.cos(t); w=np.full(t.size,2/N)
 simple=m%2==0
 if simple:w[0]=1/N
 M=[];v=[]
 for j in range(len(t)):
  M.append(c[j]**np.arange(N));v.append(x[j])
  if not (simple and j==0):
   M.append(np.r_[0,np.arange(1,N)*c[j]**np.arange(N-1)])
   v.append(-2*t[j]/np.sin(t[j]))
 pol=np.linalg.solve(M,v)
 omega=np.zeros(len(t))
 for j in range(int(simple),len(t)):
  sine=np.sin(t[j]);p2=np.arange(2,N)*np.arange(1,N-1)*pol[2:]
  g2=2/sine**2-2*c[j]*t[j]/sine**3
  omega[j]=1/((g2-np.dot(p2,c[j]**np.arange(N-2)))*sine**2/(8*x[j]))
 A=np.array([np.ones(len(t)),x,c]); rhs=rho*(A@w)
 D=omega/w
 best=-1;best_p=None
 for idx in product((-1,0,1),repeat=len(t)):
  ix=np.array(idx)
  free=ix==0; fix=ix==1
  B=A[:,free]
  H=np.diag(D[free])
  P=w*fix
  rhs2=rhs-A@P
  if free.any():
   sol=np.linalg.lstsq(np.block([[2*H,B.T],[B,np.zeros((3,3))]]),np.r_[omega[free],rhs2],rcond=None)[0]
   P[free]=sol[:len(H)]
  if np.max(np.abs(A@P-rhs))>1e-8 or np.min(P)<-1e-8 or np.min(w-P)<-1e-8:continue
  value=np.sum(D*P*(w-P))
  if value>best:best=value;best_p=P
 assert best_p is not None
 aa=(4 if simple else 8)*np.pi**2/N**2
 K=(aa*rho*(1-rho))**2/best
 baseline=aa**2*rho*(1-rho)/(w@omega)
 return K,baseline,best,best_p
for m,rho in [(5,1/3),(7,1/2),(8,1/3),(11,1/6),(11,1/3),(11,1/2)]:
 K,V,B,P=calc(m,rho)
 print(f"m={m:2d} rho={rho:.6f} K={K:.13f} uniform={V:.13f} optimum={B:.9f} P={P}")
