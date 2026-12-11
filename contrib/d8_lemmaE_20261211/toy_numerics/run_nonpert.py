"""Measurement 3: beyond the perturbative regime.  Full model only (plus SW
effective models where they still make sense), lam comparable to the code
bandwidth (4 tau), mobile defects, larger eps.  Records the finite-size
tower, c (Casimir with v from the current mode) and the ground-state defect
density.  usage: python3 run_nonpert.py CONFIG  -> data_<CONFIG>.json
[numerical]  Provenance: toy_numerics workstream, Claude Opus 5.5, 2026-12-11.
"""
import sys, json, time
import numpy as np
from ed_core import Sector, lowest, ground_vec, digit_count
from models import model_M1, model_M2, model_M3, full_terms, eff_ring_terms
from run_scaling import measure

BASE_M1 = dict(tau=1.0, V=0.5, eps=0.5, eps1=0.3, mu=0.5, mu1=0.5)
CONFIGS = {}
for lam in (4.0, 2.0, 1.0, 0.5):
    CONFIGS['M1_lam%g' % lam] = dict(model='M1', par=dict(BASE_M1, lam=lam), Jfull=[6, 8, 10, 12, 14, 16],
                                     Jeff=[6, 8, 10, 12, 14, 16], nmax=4, defect_digits=[2])
CONFIGS['M1_lam2_eps1'] = dict(model='M1', par=dict(BASE_M1, lam=2.0, eps=1.0, eps1=0.6),
                               Jfull=[6, 8, 10, 12, 14, 16], Jeff=[], nmax=0, defect_digits=[2])
for lam in (4.0, 2.0):
    CONFIGS['M2_lam%g' % lam] = dict(model='M2', par=dict(tau=1.0, V=0.5, lam=lam, eps=0.5, gam=0.5, mu=0.5,
                                                         sigA=-1.0, sigB=1.0),
                                     Jfull=[6, 8, 10, 12, 14], Jeff=[6, 8, 10, 12, 14], nmax=4,
                                     defect_digits=[2, 3])


def make_model(name, par):
    return {'M1': model_M1, 'M2': model_M2, 'M3': model_M3}[name](**par)


def main(cfg_name):
    cfg = CONFIGS[cfg_name]
    m = make_model(cfg['model'], cfg['par'])
    unit = m['unit_charge']
    res = dict(config=cfg_name, model=cfg['model'], par=cfg['par'], full={}, eff={})
    t0 = time.time()
    qc = [m['q'][i] for i in np.nonzero(m['code'])[0]]
    for n in range(1, cfg['nmax'] + 1):
        terms, dc, _ = eff_ring_terms(m, n, r=max(n + 1, 2))
        for J in cfg['Jeff']:
            if J <= n + 1:
                continue
            res['eff'].setdefault(J, {})[n] = measure(J, dc, qc, unit * J // 2, unit, terms)
    print('eff done', time.time() - t0, flush=True)
    for J in cfg['Jfull']:
        r = measure(J, m['d'], m['q'], unit * J // 2, unit, full_terms(m))
        sec = Sector(J, m['d'], m['q'], unit * J // 2, 0)
        e, v = ground_vec(sec, full_terms(m))
        nd = sum(digit_count(sec, dg) for dg in cfg['defect_digits'])
        r['defect_density'] = float(np.sum(np.abs(v) ** 2 * nd) / J)
        res['full'][J] = r
        print('full', J, r, time.time() - t0, flush=True)
        json.dump(res, open('data_%s.json' % cfg_name, 'w'), indent=1)
    json.dump(res, open('data_%s.json' % cfg_name, 'w'), indent=1)


if __name__ == '__main__':
    main(sys.argv[1])
