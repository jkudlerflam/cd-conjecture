"""Calibration of the c extraction on pure code chains (no defects).
XX (V=0, c=1 exactly; also closed form) and XXZ via V = 0.5, 1.0
(Delta = V/(2 tau) = 0.25, 0.5).  Writes calib_c.json.  [numerical]
Provenance: toy_numerics workstream, Claude Opus 5.5 subagent, 2026-12-11.
"""
import json
import numpy as np
from ed_core import Sector, lowest
from cft_fit import velocity, casimir_c


def code_terms(tau, V):
    h = np.zeros((4, 4))
    h[1, 2] = h[2, 1] = -tau   # |10> <-> |01>  (index a + 2b)
    h[3, 3] = V
    return [(2, h)]


def run(tau, V, Js):
    t = code_terms(tau, V)
    E0, Ek1 = [], []
    for J in Js:
        E0.append(lowest(Sector(J, 2, [0, 1], J // 2, 0), t, nev=1)[0])
        Ek1.append(lowest(Sector(J, 2, [0, 1], J // 2, 1), t, nev=1)[0])
    vJ, v = velocity(Js, E0, Ek1)
    c3, c2 = casimir_c(Js, E0, v)
    return dict(Js=Js, E0=list(map(float, E0)), Ek1=list(map(float, Ek1)), vJ=vJ.tolist(), v=v,
                c_triples=c3, c_pairs=c2)


if __name__ == '__main__':
    out = {}
    # closed form XX: E0 = -2 tau / sin(pi/J); Ek1 - E0 = 2 tau [cos(kF_last) - cos(kF_last + 2pi/J)]
    Js = list(range(8, 202, 2))
    E0 = [-2 / np.sin(np.pi / J) for J in Js]
    # top occupied k = (N-1) pi/J (both BC cases, measured symmetrically): last occupied at pi/2 - pi/J
    Ek1 = [E0[i] + 2 * (np.cos(np.pi / 2 - np.pi / J) - np.cos(np.pi / 2 + np.pi / J)) for i, J in enumerate(Js)]
    vJ, v = velocity(Js, E0, Ek1)
    c3, c2 = casimir_c(Js, E0, v)
    out['XX_closed_form'] = dict(v=v, c_triples_sample=[x for x in c3 if x[0] in (12, 16, 20, 24, 50, 100, 200)],
                                 c_pairs_sample=[x for x in c2 if x[0] in (12, 16, 20, 24, 50, 100, 200)])
    for V in (0.0, 0.5, 1.0):
        out['ED_V%.1f' % V] = run(1.0, V, list(range(6, 26, 2)))
        print(V, out['ED_V%.1f' % V]['v'], out['ED_V%.1f' % V]['c_triples'], flush=True)
    json.dump(out, open('calib_c.json', 'w'), indent=1)
