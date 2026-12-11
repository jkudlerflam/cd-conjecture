"""Compute the exact des Cloizeaux effective Hamiltonian on P4 in every momentum sector.
usage: python run_heff.py q L eps tag [tuned] [jets.json]
Real jets assumed (sector L-k obtained by complex conjugation of sector k)."""
import sys, json, time, numpy as np
from ed import *; from heff import *; from common import in_P4
q, L, eps, tag = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
tuned = len(sys.argv) > 5 and sys.argv[5] == 'tuned'
J = jets_default(q)
if len(sys.argv) > 6:
    extra = {int(k): v for k, v in json.load(open(sys.argv[6])).items()}
    J = add(J, extra)
assert all(np.isrealobj(np.array(list(d.values()))) for d in J.values())
mom = Momentum(L); h, s = bond_eps(J, eps)
f = lambda r: in_P4(r, L, q, tuned)
out = {}; infos = []
T0 = time.time()
for k in range(L//2+1):
    t0 = time.time()
    import os
    cache = 'cache/q%d_L%d_eps%g_%s_k%d.npz' % (q, L, eps, tag, k)
    if os.path.exists(cache):
        z = np.load(cache, allow_pickle=True); info = z['info'].item()
        out['H%d' % k] = z['H']; out['reps%d' % k] = z['reps']; out['pers%d' % k] = z['pers']
        infos.append(info); print('cached', info, flush=True); continue
    method = 'dense' if L <= 14 else 'fesh'
    res, info = band_sector(mom, k, h, s, f, method, sigma=3*eps**6)
    if res is None:
        continue
    e, A, reps, pers = res
    H, smin = des_cloizeaux(e, A)
    info.update(smin=float(smin), emin=float(e.min()), emax=float(e.max()), secs=time.time()-t0)
    infos.append(info); print(info, flush=True)
    out['H%d' % k] = H; out['reps%d' % k] = reps; out['pers%d' % k] = pers
    os.makedirs('cache', exist_ok=True)
    np.savez(cache, H=H, reps=reps, pers=pers, info=np.array(info, dtype=object))
    del res, A
np.savez_compressed('heff_q%d_L%d_eps%g_%s.npz' % (q, L, eps, tag), **out)
json.dump(dict(q=q, L=L, eps=eps, tag=tag, tuned=tuned, J={str(k): {a: float(np.real(b)) for a, b in d.items()} for k, d in J.items()},
               sectors=infos, secs=time.time()-T0), open('heff_q%d_L%d_eps%g_%s.json' % (q, L, eps, tag), 'w'), indent=1, default=float)
