"""iDMRG finite-entanglement scaling (velocity independent): S vs ln xi, c = 6 dS/dln xi.
python fes_run.py MODEL PARAM CELL chi1 chi2 ...   (MODEL: sp4 | tj3 | ...)  -> json to stdout."""
import sys, json, time
from common import *
from dmrg import idmrg_scan, fit_fes

def model(name, p):
    if name == 'sp4':
        import sp4_ed
        return sp4_ed.bond(p * np.pi), sp4_ed.Q2, [0, 3, 1, 2]
    if name == 'su4lam':      # h = P + lam K (Sp(4)-invariant), same line as sp4 up to scale/constant
        import sp4_ed
        P = swap(); K = 4 * PJ[0]
        return (P + p * K).astype(complex), sp4_ed.Q2, [0, 3, 1, 2]
    raise ValueError(name)

if __name__ == '__main__':
    name, p, cell = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
    chis = [int(x) for x in sys.argv[4:]]
    h, q, unit = model(name, p)
    init = (unit * (cell // len(unit) + 1))[:cell]
    t = time.time()
    rows, psi = idmrg_scan(h, 4, chis, cell=cell, qloc=q, init=init, verbose=True)
    c, slopes = fit_fes(rows, last=3)
    print(json.dumps(dict(model=name, p=p, cell=cell, rows=[{k: v for k, v in r.items() if k != 'S'} | {'S': r['S']} for r in rows],
                          c_fit=c, slopes=slopes, t=time.time() - t)), flush=True)
