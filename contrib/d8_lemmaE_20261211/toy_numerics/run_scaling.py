"""Measurement 1: full model vs bare code vs SW effective code models
(orders 2..nmax), finite-size spectra on rings of J cells.

usage: python3 run_scaling.py CONFIG   (CONFIG in configs below)
Writes data_<CONFIG>.json.  [numerical]

Quantities per J (all in the half-filled sector N = J/2 payload fermions,
spin-periodic ring; Q = charge):
  E0      ground energy (k = 0 sector; checked against k = J/2)
  E0b     second level at k = 0
  Ek1,Ek2 lowest levels at k = 2pi/J, 4pi/J
  Ep, Em  ground energies at N+1 and N-1 (min over k = 0, J/2)
for the full model ('full') and the effective code models ('eff1' = P H P =
bare code model, 'eff2', ..., 'effN').

Provenance: toy_numerics workstream, Claude Opus 5.5 subagent, 2026-12-11.
"""
import sys, json, time
import numpy as np
from ed_core import Sector, lowest
from models import model_M1, model_M2, model_M3, full_terms, eff_ring_terms

CONFIGS = {
    # perturbative regime, neutral defects, interacting code (XXZ Delta=0.25)
    'M1_pert': dict(model='M1', par=dict(tau=1.0, V=0.5, lam=8.0, eps=0.5, eps1=0.3, mu=0.3, mu1=0.2),
                    Jfull=[6, 8, 10, 12, 14, 16], Jeff=[6, 8, 10, 12, 14, 16, 18, 20, 22, 24], nmax=5),
    # same, weaker coupling (eps scaling check)
    'M1_pert_half': dict(model='M1', par=dict(tau=1.0, V=0.5, lam=8.0, eps=0.25, eps1=0.15, mu=0.3, mu1=0.2),
                         Jfull=[6, 8, 10, 12, 14, 16], Jeff=[6, 8, 10, 12, 14, 16], nmax=5),
    # d=8 mimic: charged heads, A fermionic / B bosonic relative to payload
    'M2_pert': dict(model='M2', par=dict(tau=1.0, V=0.5, lam=8.0, eps=0.5, gam=0.5, mu=0.3, sigA=-1.0, sigB=1.0),
                    Jfull=[6, 8, 10, 12, 14], Jeff=[6, 8, 10, 12, 14, 16, 18, 20, 22, 24], nmax=5),
    # same with "bosonic" A (no grading mismatch) for comparison
    'M2_pert_bos': dict(model='M2', par=dict(tau=1.0, V=0.5, lam=8.0, eps=0.5, gam=0.5, mu=0.3, sigA=1.0, sigB=1.0),
                        Jfull=[6, 8, 10, 12, 14], Jeff=[6, 8, 10, 12, 14], nmax=5),
}


def make_model(name, par):
    return {'M1': model_M1, 'M2': model_M2, 'M3': model_M3}[name](**par)


def measure(J, d, q, Qhalf, unit, terms, extra_k=True):
    out = {}
    e0 = lowest(Sector(J, d, q, Qhalf, 0), terms, nev=2)
    out['E0'], out['E0b'] = float(e0[0]), float(e0[1])
    eh = lowest(Sector(J, d, q, Qhalf, J // 2), terms, nev=1)
    out['E0_kpi'] = float(eh[0])
    out['Ek1'] = float(lowest(Sector(J, d, q, Qhalf, 1), terms, nev=1)[0])
    out['Ek2'] = float(lowest(Sector(J, d, q, Qhalf, 2), terms, nev=1)[0])
    for lab, dq in (('Ep', unit), ('Em', -unit)):
        vals = [lowest(Sector(J, d, q, Qhalf + dq, kk), terms, nev=1)[0] for kk in (0, J // 2)]
        out[lab] = float(min(vals))
    return out


def main(cfg_name):
    cfg = CONFIGS[cfg_name]
    m = make_model(cfg['model'], cfg['par'])
    unit = m['unit_charge']
    res = dict(config=cfg_name, model=cfg['model'], par=cfg['par'], full={}, eff={})
    t0 = time.time()
    # effective terms
    effterms = {}
    for n in range(1, cfg['nmax'] + 1):
        terms, dc, G = eff_ring_terms(m, n, r=max(n + 1, 2))
        effterms[n] = terms
    # locality check for order 4: range-6 extraction must equal range-5 one
    if cfg['model'] != 'M3':
        _, dc, G5 = eff_ring_terms(m, 4, r=5)
        _, dc, G6 = eff_ring_terms(m, 4, r=6)
        res['locality_check_order4'] = float(np.abs(G6 - np.kron(G5, np.eye(dc))).max())
        from models import cluster_eff
        r = cfg['nmax'] + 1
        o_r, _ = cluster_eff(m, r, cfg['nmax'])
        o_r1, _ = cluster_eff(m, r - 1, cfg['nmax'])
        # operator norm of the order-n part of the ring term G (all terms
        # ending at a given cell): size of the order-n local correction
        res['eff_term_norm_per_order'] = [
            float(np.linalg.norm(o_r[n] - np.kron(np.eye(dc), o_r1[n]), 2)) for n in range(cfg['nmax'])]
        print('term norms', res['eff_term_norm_per_order'], flush=True)
        print('locality check', res['locality_check_order4'], flush=True)
    print('eff terms built', time.time() - t0, flush=True)
    qc = [m['q'][i] for i in np.nonzero(m['code'])[0]]
    for J in cfg['Jeff']:
        res['eff'][J] = {}
        for n in range(1, cfg['nmax'] + 1):
            if J <= n + 1:
                continue
            res['eff'][J][n] = measure(J, dc, qc, unit * J // 2, unit, effterms[n])
        print('eff', J, time.time() - t0, flush=True)
        json.dump(res, open('data_%s.json' % cfg_name, 'w'), indent=1)
    for J in cfg['Jfull']:
        res['full'][J] = measure(J, m['d'], m['q'], unit * J // 2, unit, full_terms(m))
        print('full', J, res['full'][J], time.time() - t0, flush=True)
        json.dump(res, open('data_%s.json' % cfg_name, 'w'), indent=1)


if __name__ == '__main__':
    main(sys.argv[1])
