"""Composition scan of the generic-m equal-contact word model (gm.py).
usage: python gmscan.py m L N J1,J2,...  -> gmscan_m{m}_L{L}_N{N}.json
For each canonical composition: ground energy (real space, all momenta).  Reports winner, its number of residues,
lead_all = E(best comp missing >=1 residue) - E(best comp with all m residues)  (>0: all-m mixing favoured),
lead2 = E(best comp with <=2 residues) - E(winner)."""
import sys, json, time, numpy as np
from multiprocessing import Pool
import gm

m, L, N = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); Js = [float(x) for x in sys.argv[4].split(',')]
cs = sorted(set(gm.canon(c) for c in gm.comps(N, m)))


def job(c):
    P = gm.enum(m, L, c)
    out = {'dim': len(P)}
    for J in Js:
        out[J] = float(gm.low_rs(gm.build_rs(m, L, c, J, P))[0]) if len(P) else None
    return ''.join(map(str, c)), out


if __name__ == '__main__':
    t0 = time.time()
    import os
    with Pool(int(os.environ.get("NP", 1))) as pool: res = dict(pool.map(job, cs, chunksize=1))
    summ = {}
    for J in Js:
        E = {c: v[J] for c, v in res.items() if v[J] is not None}
        nres = {c: sum(1 for x in c if x != '0') for c in E}
        win = min(E, key=E.get)
        allm = [c for c in E if nres[c] == m]; miss = [c for c in E if nres[c] < m]; two = [c for c in E if nres[c] <= 2]
        ea = min(E[c] for c in allm) if allm else None; em = min(E[c] for c in miss)
        srt = sorted(E, key=E.get)
        summ[J] = dict(winner=win, nres=nres[win], E=E[win], runner=srt[1], gap_runner=E[srt[1]] - E[win],
                       best_all=min(allm, key=E.get) if allm else None, best_missing=min(miss, key=E.get),
                       lead_all=(em - ea) if allm else None, lead2=min(E[c] for c in two) - E[win],
                       best2=min(two, key=E.get))
        print(m, L, N, 'J', J, summ[J], flush=True)
    json.dump(dict(m=m, L=L, N=N, comps=res, summary=summ, time=time.time() - t0), open(f'gmscan_m{m}_L{L}_N{N}.json', 'w'), indent=1)
    print('time', round(time.time() - t0, 1))
