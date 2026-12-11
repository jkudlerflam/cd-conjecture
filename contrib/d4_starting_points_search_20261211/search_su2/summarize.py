"""Summarise a scan jsonl: one row per point with GS momenta/degeneracies, L*gap trend, Casimir c's, entanglement c.
python summarize.py data/X.jsonl [--sort c_8_10] [--top 30]"""
import json, sys, argparse
import numpy as np
ap = argparse.ArgumentParser(); ap.add_argument('f'); ap.add_argument('--sort', default='c_8_10'); ap.add_argument('--top', type=int, default=400)
ap.add_argument('--all', action='store_true')
a = ap.parse_args()
rows = [json.loads(l) for l in open(a.f)]
def key(r):
    v = r.get(a.sort, np.nan) if a.sort != 'ent' else r.get('ent', {}).get('c', np.nan)
    return -v if np.isfinite(v) else 1e9
out = []
for r in sorted(rows, key=key)[:a.top]:
    p = r.get('params') or dict(th=r['th'], ph=r['ph'])
    sz = r['sizes']
    Ls = sorted(sz, key=int)
    fm = all(abs(sz[L]['E0'] - sz[Ls[-1]]['e0'] * int(L)) < 1e-8 for L in Ls)
    tag = 'FM?' if fm else ''
    lg = ' '.join(f"{sz[L]['Lgap']:.2f}" for L in Ls)
    k0 = ' '.join(f"{sz[L]['k0']}/{sz[L]['deg']}" for L in Ls)
    cs = ' '.join(f"{k[2:]}={r[k]:.2f}" for k in r if k.startswith('c_'))
    lam = r.get('lam')
    ls = '' if lam is None else 'lam-l0=(' + ','.join(f"{x - lam[0]:.2f}" for x in lam[1:]) + ')'
    print(' '.join(f'{k}={v:.3f}' for k, v in p.items()), ls, '| k0/deg', k0, '| Lgap', lg, '|', cs,
          f"| ent={r.get('ent', {}).get('c', np.nan):.2f}", tag)
