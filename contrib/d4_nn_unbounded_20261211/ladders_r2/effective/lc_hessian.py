"""Label-sector compressibility of a label chain from DMRG ground energies (open chain, fixed content).
Couplings depend on delta only, so cyclic relabeling a->a+1 is exact; the content Hessian is circulant and
D_k = E(c0 + e_0 - e_k) - E(c0) (k = 1..m-1, D_k = D_{m-k}) gives its label eigenvalues
    lambda_q = -sum_k D_k cos(2 pi q k / m),  q = 1..m-1.
Gapless U(1) label mode q: N*lambda_q stays O(1) as N grows; gapped/ordered: N*lambda_q grows ~N.
usage: python3 lc_hessian.py m chi 'A' 'G' N1,N2,..."""
import sys, json, numpy as np
from lc_dmrg import run
m, chi = int(sys.argv[1]), int(sys.argv[2]); A = json.loads(sys.argv[3]); G = json.loads(sys.argv[4])
Ns = [int(x) for x in sys.argv[5].split(',')]
for N in Ns:
    c0 = [N // m] * m
    E0 = run(m, N, chi, A, G, c0, sweeps=20)[0]
    D = np.zeros(m)
    for k in range(1, m // 2 + 1):
        c = list(c0); c[0] += 1; c[k] -= 1
        D[k] = run(m, N, chi, A, G, c, sweeps=20)[0] - E0
        D[m - k] = D[k]
    lam = np.array([-sum(D[k] * np.cos(2 * np.pi * q * k / m) for k in range(1, m)) for q in range(1, m)])
    print('m %d N %d chi %d  D_k %s  N*lambda_q %s' % (m, N, chi, np.round(D[1:m // 2 + 1], 5), np.round(N * lam, 4)), flush=True)
