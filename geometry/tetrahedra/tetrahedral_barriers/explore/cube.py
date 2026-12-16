import numpy as np, itertools
from scipy.optimize import minimize
rng=np.random.default_rng(0)
def zc(p):
    x,y,z=p
    return np.array([(1-x)/2,(1-y)/2,(1-z)/2,(x+y+z-1)/2])
def Gmat(q):
    Z=np.array([zc(q[i]) for i in range(4)])  # Z[i][j]=z_j(q_i)
    G=np.zeros((4,4))
    for i in range(4):
        for j in range(4):
            if i!=j: G[i,j]=Z[i,j]-Z[j,j]
    return G,Z
def obj(u):
    q=np.tanh(u).reshape(4,3)
    G,Z=Gmat(q)
    if min(G[i,j] for i in range(4) for j in range(4) if i!=j)<=0: return 1e3
    return -sum(np.log(G[i,j]) for i in range(4) for j in range(4) if i!=j)
best=None
for t in range(200):
    u0=rng.normal(0,1.5,12)
    r=minimize(obj,u0,method='Nelder-Mead',options={'maxiter':20000,'maxfev':20000,'xatol':1e-10,'fatol':1e-13})
    if best is None or r.fun<best.fun: best=r
q=np.tanh(best.x).reshape(4,3); G,Z=Gmat(q)
np.set_printoptions(precision=4,suppress=True)
print('log prod',-best.fun,'g',np.exp(-best.fun/12)); print('q',q); print('G',G); print('row sums',G.sum(1))
# normals n_i = -grad z_i
n=np.array([[0.5,0,0],[0,0.5,0],[0,0,0.5],[-0.5,-0.5,-0.5]])
V=np.array(list(itertools.product([-1,1],repeat=3)))
H=0; F=0
for i in range(4):
    for j in range(i+1,4):
        W=G[i,j]*n[i]+G[j,i]*n[j]
        h=max(V@W); H+=h; F+=W@q[i]
        print((i,j),'h',round(h,4),'W.q_i',round(W@q[i],4),'W.q_j',round(W@q[j],4),'sigma',round(h-W@q[i],4))
S=G[0].sum()
print('S',S,'F',F,'F formula',S*S-sum(G[i,j]*G[j,i] for i in range(4) for j in range(i+1,4)),'H',H,' r=6')
np.save('cubeG.npy',G)
