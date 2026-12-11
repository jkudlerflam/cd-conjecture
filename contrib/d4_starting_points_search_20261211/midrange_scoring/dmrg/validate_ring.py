"""Periodic DMRG on rings vs allmix/amodel.py ED (imported read-only), min over T^m momenta."""
import sys, os, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from dmrgrun import run
from occmodel import params
AM = os.path.join(HERE, '..', '..', '..', 'qubit_midrange_labels_20261211', 'allmix')
sys.path.insert(1, AM)
import amodel
rows = []
for q, L, c, J in [(1, 24, (1, 1, 0, 1), 0.25), (1, 32, (1, 1, 1, 1), 0.1), (1, 32, (0, 2, 0, 2), 1.0),
                   (3, 24, (1, 2, 1), 0.25), (3, 30, (2, 2, 1), 0.1)]:
    p = amodel.params(q); m, t = p['m'], p['t']
    dV = {1: {5: -16/3, 6: -20/3, 7: -2}, 3: {5: -2, 7: -2, 8: -8 / t}}[q]
    reps = amodel.enum_reps(L, m, sum(c), c); es = []
    for k in range(L // m):
        pr = amodel.build(q, L, c, k, reps)
        if pr['n']:
            H = amodel.assemble(pr, J=J, Js=None, J2=J if q == 1 else 0, dV=dV, t=t)
            es.append(amodel.lowest(H, 1)[0] / t)
    eam = min(es)
    r, psi, M = run(q, L, c, J, U=100.0, periodic=True, chis=(64, 128, 200))
    rows.append(dict(kind='ring', q=q, L=L, compo=c, J=J, E_amodel=eam, E_dmrg=r['E'] / t, diff=r['E'] / t - eam,
                     chi=r['hist'][-1]['maxchi']))
    print(rows[-1], flush=True)
json.dump(rows, open('validate_ring.json', 'w'), indent=1)
