import sys, numpy as np

import full
np.set_printoptions(precision=4,suppress=True,linewidth=160)
for fn in sys.argv[1:]:
    G=np.load(fn); print(fn); print(G, 'S',G[0].sum(),flush=True)
    r=full.solve(G,useS0=True,verbose=False,iters=45,starts=22,seed=3)
    if r is None: print('  infeasible'); continue
    H,d,sig,cutinfo,duals=r
    print('  with S0 facets and containment: H = %.4f'%H,' d',np.round(d,3),' sigma',np.round(sig,3),flush=True)
    if duals is not None:
        for (info,cs,cd,rhs),y in zip(cutinfo,duals):
            if y>1e-5: print('   active cut, multiplier %.3f:'%y, info)
