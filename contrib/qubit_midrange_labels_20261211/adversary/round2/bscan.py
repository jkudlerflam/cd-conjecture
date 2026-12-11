"""Claim B finite-size scan with the independent med.py.
usage: python bscan.py q L kset(all|0) J1,J2,... mode  -> b_q{q}_L{L}_{mode}.json
mode: 'eq' (q=1: J2=J; q=3: Js=J), 'j20' (q=1 J2=0), 'js0' (q=3 Js=0).
All compositions up to residue relabelling symmetries (cyclic shift, reflection)."""
import sys, json, time, numpy as np
from multiprocessing import Pool
from med import build, low, comps, canon, PAR

q, L = int(sys.argv[1]), int(sys.argv[2]); kset = sys.argv[3]
Js_ = [float(x) for x in sys.argv[4].split(',')]; mode = sys.argv[5]
ncore = int(sys.argv[6]) if len(sys.argv) > 6 else 2
m = PAR[q]['m']; t = PAR[q]['t']; N = L // (8 if q == 1 else 6)
if len(sys.argv) > 7: N = int(sys.argv[7])
P = L // m
ks = list(range(P // 2 + 1)) if kset == 'all' else [int(x) for x in kset.split(',')]
cs = sorted(set(canon(c) for c in comps(N, m)))


def job(c):
    out = {}
    for J in Js_:
        kw = dict(J=J)
        if q == 1: kw['J2'] = J if mode == 'eq' else 0.
        else: kw['Js'] = J if mode == 'eq' else 0.
        best = None
        for k in ks:
            H = build(q, L, c, k, **kw)
            if H.shape[0] == 0: continue
            e = low(H, 2) / t
            if best is None or e[0] < best[0]: best = (float(e[0]), k, float(e[1]) if len(e) > 1 else None)
        out[J] = best
    return ''.join(map(str, c)), out


if __name__ == '__main__':
    t0 = time.time()
    with Pool(ncore) as pool:
        res = dict(pool.map(job, cs))
    summ = {}
    for J in Js_:
        order = sorted(res, key=lambda c: res[c][J][0])
        summ[J] = [(c, res[c][J][0], res[c][J][1]) for c in order]
        print(f'q={q} L={L} N={N} J={J} {mode}:', ' | '.join(f'{c}:{e:.4f}(k{k})' for c, e, k in summ[J][:8]), flush=True)
    json.dump(dict(q=q, L=L, N=N, mode=mode, ks=ks, res=summ, sec=time.time() - t0),
              open(f'b_q{q}_L{L}_N{N}_{mode}_k{kset}.json', 'w'), indent=0)
    print('sec', round(time.time() - t0, 1))
