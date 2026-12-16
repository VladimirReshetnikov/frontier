import numpy as np, sys
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from arcs import set_partitions, PAIRS
P64 = np.array(set_partitions(6, 4))
ONE = (P64[:, :, None] == np.arange(4)[None, None, :]).astype(float)
def group_T(G):
    vec = np.zeros((6, 4))
    for n, (s, t) in enumerate(PAIRS):
        vec[n, s] = G[s, t]; vec[n, t] = G[t, s]
    Gs = np.einsum('pvg,vc->pgc', ONE, vec)
    M = Gs[:, :3, 1:] - Gs[:, :3, 0:1]
    return np.abs(np.linalg.det(M))
if __name__ == '__main__':
    G = np.load(sys.argv[1])
    T = group_T(G)
    idx = np.argsort(-T)[:10]
    for i in idx: print(P64[i].tolist(), 'T', round(T[i], 5), '3T^(1/3)', round(3 * T[i] ** (1 / 3), 5))
