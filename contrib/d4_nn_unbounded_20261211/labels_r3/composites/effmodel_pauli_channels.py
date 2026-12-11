"""Effective label chain of fermionic spin-S composites that pass through a Pauli-restricted overlap state
(README section 3, lemma C3):  H = - sum_i sum_{J in A} w_J Pi_J(i,i+1),  A = exchange-antisymmetric channels.
Equal w_J  <=>  H = (w/2)(P - 1): the SU(2S+1) Sutherland chain (c = 2S).  This script scans the ratio of the
antisymmetric-channel weights (only SU(2) symmetry left) and reports ring ED ground momentum, gap structure and the
ring-entropy chord estimate of c.
usage: [KS=0,3,6] OMP_NUM_THREADS=1 python3 effmodel_pauli_channels.py S L r1 r2 ...      (r = w_low / w_high, two channels)
       for S = 1 there is a single antisymmetric channel (J = 1), i.e. exactly the SU(3) point."""
import os, sys, json, time
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../numerics/tools'))
sys.path.insert(0, HERE)
import numpy as np
from ed import Sector, entropies
from spinS import proj, antisym_channels, charges


def bond_pauli(S, wdict):
    Pi = proj(S)
    return -sum(wdict[J] * Pi[J] for J in wdict)


def analyse(h, S, L, ks=None, nev=3):
    n = int(round(2 * S + 1)); q = charges(S); Q = int(round(L * S))
    cache = {}; res = {}
    best = None
    for k in (range(L) if ks is None else ks):
        sec = Sector(h, n, L, k, q, Q, cache=cache)
        w, V = sec.lowest(nev, vecs=True)
        res[k] = w.tolist()
        if best is None or w[0] < best[0] - 1e-10:
            best = (w[0], k, sec, V[:, 0])
    E0, k0, sec, v = best
    psi = sec.to_full(v)
    ells = np.arange(1, L // 2 + 1)
    Sent = entropies(psi, n, L, ells)
    x = np.log(L / np.pi * np.sin(np.pi * ells / L))
    sel = ells >= 2
    c = 3 * np.polyfit(x[sel], Sent[sel], 1)[0]
    allE = sorted((e, k) for k in res for e in res[k])
    return dict(E0=E0, k0=k0, c_chord=float(c), S_ent=Sent.tolist(), low=[(float(e - E0), k) for e, k in allE[:8]])


if __name__ == '__main__':
    S = float(sys.argv[1]); L = int(sys.argv[2]); rs = [float(x) for x in sys.argv[3:]] or [1.0]
    A = antisym_channels(S)
    out = []
    for r in rs:
        t = time.time()
        if len(A) == 1:
            w = {A[0]: 1.0}
        else:
            w = {J: 1.0 for J in A}; w[A[0]] = r      # A[0] = lowest antisymmetric J
        h = bond_pauli(S, w)
        ks = [int(x) for x in os.environ['KS'].split(',')] if os.environ.get('KS') else None
        d = analyse(h, S, L, ks=ks)
        d.update(S=S, L=L, r=r, w={int(k): v for k, v in w.items()}, time=time.time() - t)
        print(json.dumps({k: (np.round(v, 4).tolist() if isinstance(v, list) and k != 'low' else v) for k, v in d.items()}), flush=True)
        out.append(d)
    json.dump(out, open(os.path.join(HERE, f'data_pauli_S{S}_L{L}.json'), 'w'))
