#!/usr/bin/env python3
"""Independent floating-point falsification checks; not part of the proof.

Compare the arc-chain identity with a mixed volume computed by polarization
of Minkowski sums. Also compare the contact-defect bound with actual hull volume.
Requires NumPy and SciPy.
"""
import itertools
import numpy as np
from scipy.spatial import ConvexHull
rng=np.random.default_rng(146372)
P=np.eye(4)
max_identity_error=0.
minimum_volume_slack=float('inf')
minimum_mixed_slack=float('inf')
for trial in range(1000):
    n=int(rng.integers(2,25))
    Z=1-3*rng.dirichlet(np.ones(4)*rng.uniform(.15,3.),n)
    K=np.vstack([P,Z])
    c=K[np.argmin(K,axis=0)]
    # Perturb to make each coordinate minimum unique, exactly as in the proof.
    c=c+1e-4*np.ones((4,4))-4e-4*np.eye(4)
    Q=np.vstack([P,c])
    a=-np.diag(c)
    L=1+a.sum()
    defects=sum(max(0.,a[i]*a[j]-c[i,j]*c[j,i]) for i,j in itertools.combinations(range(4),2))
    volume_ratio=6*ConvexHull(Q[:,:3]).volume
    minkowski=(P[:,None,:3]+Q[None,:,:3]).reshape(-1,3)
    minkowski_ratio=6*ConvexHull(minkowski).volume
    # |P+Q|/|P| = 1 + 3L + 3V(P,Q,Q)/|P| + |Q|/|P|.
    mixed_ratio=(minkowski_ratio-1-3*L-volume_ratio)/3
    chain_sum=0.
    for i,j in itertools.combinations(range(4),2):
        D=Q[:,[i,j]]
        cyc=D[ConvexHull(D).vertices]
        for p,q in zip(cyc,np.roll(cyc,-1,axis=0)):
            dx,dy=q-p
            if dx>=-1e-12 and dy<=1e-12:
                chain_sum+=p[0]*q[1]-p[1]*q[0]
    error=abs(mixed_ratio-L-chain_sum)
    max_identity_error=max(max_identity_error,error)
    minimum_volume_slack=min(minimum_volume_slack,volume_ratio-L-defects)
    minimum_mixed_slack=min(minimum_mixed_slack,mixed_ratio-L-defects)
    assert error<1e-8, (trial,error)
    assert volume_ratio>=L+defects-1e-8, trial
    assert mixed_ratio>=L+defects-1e-8, trial
print('1000 independent random contact hulls checked')
print('Maximum mixed-volume / chain-identity error:',max_identity_error)
print('Minimum hull-volume / defect-bound slack:',minimum_volume_slack)
print('Minimum mixed-volume / defect-bound slack:',minimum_mixed_slack)
print('All floating-point falsification checks passed (not a proof)')
