"""Validate ed.py against micro.microscopic (L=8, both branches, random extra jets) and
check the momentum-basis construction against dense projection (L=8, L=10)."""
import sys, numpy as np, time
sys.path.insert(0, '../../qubit_mobile_labels_20261210/exchange_order')
import micro
from ed import *
rng = np.random.default_rng(1)
for q in (1, 3):
    extra = {k: {key: rng.normal()+(1j*rng.normal() if key in 'tpfab' else 0) for key in KEYS} for k in (3, 4, 5)}
    for k in extra: extra[k]['s'] = rng.normal()
    Jm = micro.add_jets(micro.default_jets(q), extra)
    Je = add(jets_default(q), extra)
    L = 8; eps = 0.37
    Hm = micro.microscopic(L, Jm, 6)
    Hm = sum(eps**k*Hk for k, Hk in enumerate(Hm))
    He = full_H(L, Je, eps)
    print('q', q, 'L=8 max|H_ed - H_micro| =', abs(Hm-He).max(), ' herm', abs(He-He.conj().T).max())
    # momentum check
    for L in (8, 10):
        H = full_H(L, Je, eps).toarray()
        mom = Momentum(L); h, s = bond_eps(Je, eps)
        evs_all = []
        err = 0
        for k in range(L):
            Hk, reps, pers = mom.H_K(k, h, s)
            V = np.zeros((1 << L, len(reps)), complex)
            for i, (r, p) in enumerate(zip(reps, pers)):
                for j in range(L):
                    V[rot(r, j, L), i] += np.exp(-2j*np.pi*k*j/L)*np.sqrt(p)/L
            err = max(err, abs(V.conj().T@H@V - Hk.toarray()).max(), abs(V.conj().T@V-np.eye(len(reps))).max())
            evs_all.append(np.linalg.eigvalsh(Hk.toarray()))
        e1 = np.sort(np.concatenate(evs_all)); e2 = np.linalg.eigvalsh(H)
        print('  L', L, 'momentum-basis err', err, ' spectrum err', abs(e1-e2).max())
