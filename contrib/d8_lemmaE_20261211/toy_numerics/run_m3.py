"""Measurement 4: two-channel code (n = 2 orbitals per cell, model M3).
Full model (J = 6, 8, 10) vs SW effective code models (orders 1..4, J up to
12).  Two current modes at k = 2pi/J -> v1, v2; Casimir c with
vbar = (v1+v2)/2 (expect c = 2).  -> data_M3_<tag>.json   [numerical]
Provenance: toy_numerics workstream, Claude Opus 5.5 subagent, 2026-12-11.
"""
import sys, json, time
import numpy as np
from ed_core import Sector, lowest
from models import model_M3, full_terms, eff_ring_terms

PARS = {'pert': dict(taua=1.0, taub=1.0, U=1.0, V=0.3, lam=8.0, eps=0.5, eps1=0.3, mu=0.3),
        'lam2': dict(taua=1.0, taub=1.0, U=1.0, V=0.3, lam=2.0, eps=0.5, eps1=0.3, mu=0.5)}


def measure(J, d, q, terms):
    Q = J // 2 + 100 * (J // 2)
    out = {}
    out['E0'] = float(lowest(Sector(J, d, q, Q, 0), terms, nev=1)[0])
    out['E0_kpi'] = float(lowest(Sector(J, d, q, Q, J // 2), terms, nev=1)[0])
    e1 = lowest(Sector(J, d, q, Q, 1), terms, nev=2)
    out['Ek1'], out['Ek1b'] = float(e1[0]), float(e1[1])
    out['Ek2'] = float(lowest(Sector(J, d, q, Q, 2), terms, nev=1)[0])
    out['E0b'] = out['Ek2']  # placeholder (not used)
    for lab, dq in (('Ep', 1), ('Em', -1)):
        out[lab] = float(min(lowest(Sector(J, d, q, Q + dq, kk), terms, nev=1)[0] for kk in (0, J // 2)))
    return out


def main(tag):
    par = PARS[tag]
    m = model_M3(**par)
    res = dict(config='M3_' + tag, par=par, full={}, eff={})
    t0 = time.time()
    qc = m['q'][:4]
    for n in range(1, 5):
        terms, dc, _ = eff_ring_terms(m, n, r=max(n + 1, 2))
        for J in (6, 8, 10, 12):
            if J <= n + 1:
                continue
            res['eff'].setdefault(J, {})[n] = measure(J, dc, qc, terms)
        print('eff order', n, time.time() - t0, flush=True)
        json.dump(res, open('data_M3_%s.json' % tag, 'w'), indent=1)
    for J in (6, 8, 10):
        res['full'][J] = measure(J, m['d'], m['q'], full_terms(m))
        print('full', J, res['full'][J], time.time() - t0, flush=True)
        json.dump(res, open('data_M3_%s.json' % tag, 'w'), indent=1)


if __name__ == '__main__':
    main(sys.argv[1])
