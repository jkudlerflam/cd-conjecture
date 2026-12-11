"""Literal-bond check of README C4 with candidates/r3_comp_spin1_channels.py (ferro choice e_2 = -V).
Open chain of L sites, N objects (hard-core spin-1 fermions; on an open NN chain hard-core objects never pass, so
statistics only enters through the contact term, already in the bond).  Reports
 (a) the lowest energy for each total spin J of N objects  -> like (max-J) channel lowest?  (requirement 2')
 (b) cluster energies E_N per object for N = 1..Nmax (superadditivity -> clusters merge: no size selection, req. (1)).
usage: python3 effmodel_ferro_clusters.py L Nmax V t"""
import sys, os, itertools, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../candidates'))
from r3_comp_spin1_channels import bond, _spin1

L = int(sys.argv[1]); Nmax = int(sys.argv[2]); V = float(sys.argv[3]); t = float(sys.argv[4])
h = bond(t=t, e=(0.0, 0.0, -V))
Sx, Sy, Sz = _spin1()
def emb(o):
    O = np.zeros((4, 4), complex); O[1:, 1:] = o; return O
mz = np.array([0, 1, 0, -1])


def sector(N, M):
    confs = [c for c in itertools.product(range(4), repeat=L) if sum(1 for a in c if a) == N and sum(mz[a] for a in c) == M]
    return confs


def Hmat(confs, op2):
    idx = {c: i for i, c in enumerate(confs)}
    H = np.zeros((len(confs), len(confs)), complex)
    for c in confs:
        i = idx[c]
        for x in range(L - 1):
            col = op2[:, 4 * c[x] + c[x + 1]]
            for ab in np.nonzero(np.abs(col) > 1e-13)[0]:
                c2 = list(c); c2[x], c2[x + 1] = divmod(ab, 4); c2 = tuple(c2)
                if c2 in idx:
                    H[idx[c2], i] += col[ab]
    return H


out = {}
for N in range(1, Nmax + 1):
    EJ = {}
    # lowest energy with total spin J = lowest in Sz=J minus states with larger J: use E_min(M) monotone: E(J) via Sz sectors
    Emin = {}
    for M in range(0, N + 1):
        confs = sector(N, M)
        w = np.linalg.eigvalsh(Hmat(confs, h))
        Emin[M] = w[0]
    # Sz=M lowest = min_{J>=M} E(J); report the M-sequence; strictly increasing => lowest state has J = M=0 ...
    out[N] = {M: float(Emin[M]) for M in Emin}
    print('N', N, 'E_min(Sz=M), M=0..N:', np.round([Emin[M] for M in range(N + 1)], 5),
          ' ground spin = max J' if abs(Emin[N] - Emin[0]) < 1e-9 else ' ground spin < max', flush=True)
E1 = out[1][0]
print('E_N - N*E_1 (binding):', {N: round(out[N][0] - N * E1, 4) for N in out})
print('E_N / N:', {N: round(out[N][0] / N, 4) for N in out})
json.dump(dict(L=L, V=V, t=t, Emin=out), open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f'data_ferro_L{L}_V{V}_t{t}.json'), 'w'))
