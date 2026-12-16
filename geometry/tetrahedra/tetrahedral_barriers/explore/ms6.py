import sys, numpy as np, warnings, time
warnings.filterwarnings('ignore')
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from scipy.optimize import minimize
import facet
from model import decode, tree_sum
from multistart import encode
MODE=sys.argv[3]
def val(x, detail=False):
    P=decode(x[:-1]); St=(tree_sum(P)/64)**(1/3); S=St*(1+x[-1]**2); G=S*P
    cm=G.max(axis=0).sum(); pen=0
    if cm>3+S: pen=10*(cm-3-S)
    v=facet.lp(G,MODE,True)
    if detail: return v,G
    return v+pen
if __name__=='__main__':
    n=int(sys.argv[1]); seed=int(sys.argv[2]); rng=np.random.default_rng(seed); best=[]
    np.set_printoptions(precision=4,suppress=True,linewidth=150)
    starts=[np.concatenate([encode(np.load(f)),[0.0]]) for f in sys.argv[4:]]
    for t in range(n+len(starts)):
        if t<len(starts): x0=starts[t]
        else:
            G0=np.exp(rng.normal(0,rng.choice([0.05,0.15,0.3,0.5]),(4,4))); np.fill_diagonal(G0,0)
            x0=np.concatenate([encode(G0),[rng.uniform(0,0.3)]])
        r=minimize(val,x0,method='Nelder-Mead',options={'xatol':1e-6,'fatol':1e-8,'maxiter':1500,'maxfev':1500})
        r=minimize(val,r.x,method='Nelder-Mead',options={'xatol':1e-7,'fatol':1e-9,'maxiter':1500,'maxfev':1500})
        best.append((r.fun,r.x))
        print(t,'value %.5f'%r.fun,' best so far %.5f'%min(b[0] for b in best),flush=True)
    best.sort(key=lambda z:z[0])
    v,G=val(best[0][1],True); print('MIN',v); print(G); np.save('ms6_%s_%d.npy'%(MODE,seed),G)
