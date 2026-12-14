"""Adversary: exact residue-count distributions P(n_a) of the final (chi = 1024) production MPS, from the
checkpoints, via the generating function <prod_blocks exp(i th R_a)> at th = 2 pi k/(N+1)  (one transfer pass each).
Also the midpoint entropy recomputed from the MPS and the Shannon entropy of P(n_a) for comparison.
usage: python adv_compdist.py CKPT [CKPT ...] --out ../results/compdist.json"""
import sys, os, json, pickle, time, argparse
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import k3model                                       # noqa: F401  (classes needed to unpickle)
from tenpy.linalg import np_conserved as npc
ap = argparse.ArgumentParser(); ap.add_argument('ckpts', nargs='+'); ap.add_argument('--out'); a = ap.parse_args()
res = []; t0 = time.time()
for path in a.ckpts:
    ck = pickle.load(open(os.path.expanduser(path), 'rb'))
    for z, psi in ck['psi'].items():
        st = ck['stages'][z][-1]
        L = psi.L; site = psi.sites[0]; N = int(round(sum(st['Rtot'])))
        Rd = [np.real(site.get_op(f'R{r}').to_ndarray().diagonal()) for r in range(4)]
        row = dict(ckpt=os.path.basename(path), z=int(z), chi=st['chi'], N=N, Rtot=st['Rtot'], Smid_json=st['Smid'],
                   Smid_mps=float(psi.entanglement_entropy()[L // 2 - 1]), norm=float(psi.norm), P={})
        for r in range(4):
            ths = 2 * np.pi * np.arange(N + 1) / (N + 1); G = []
            for th in ths:
                op = npc.diag(np.exp(1j * th * Rd[r]), site.leg, dtype=np.complex128)
                op.iset_leg_labels(['p', 'p*'])
                G.append(complex(psi.expectation_value_multi_sites([op] * L, 0)))
            G = np.array(G)
            P = np.real(np.fft.fft(G)) / (N + 1)      # G_k = sum_n P_n e^{i th_k n}  ->  P_n = (1/(N+1)) sum_k G_k e^{-i th_k n}
            row['P'][str(r)] = [round(float(x), 8) for x in P]
            mean = float(np.dot(np.arange(N + 1), P)); var = float(np.dot(np.arange(N + 1) ** 2, P) - mean ** 2)
            pp = P[P > 1e-12]
            row[f'mean{r}'] = mean; row[f'var{r}'] = var; row[f'H{r}'] = float(-np.sum(pp * np.log(pp)))
        res.append(row); print(json.dumps({k: v for k, v in row.items() if k != 'P'}), f'({time.time()-t0:.0f}s)', flush=True)
        json.dump(res, open(a.out, 'w'), indent=1)
