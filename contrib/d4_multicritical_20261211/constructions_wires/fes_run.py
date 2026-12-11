"""iDMRG finite-entanglement scaling (velocity independent): S vs ln xi, c = 6 dS/dln xi.
python fes_run.py MODEL PARAM CELL chi1 chi2 ...   (MODEL: sp4 | tj3 | ...)  -> json to stdout."""
import sys, json, time
from common import *
import dmrg
from dmrg import idmrg_scan, fit_fes

def _split_elem(h, d, qloc, tol=1e-12):
    # h = sum_{a',a} |a'><a| (x) B_{a'a}: each A an elementary matrix, so every term has a definite charge
    T = np.asarray(h, complex).reshape(d, d, d, d)
    A, B = [], []
    for a2 in range(d):
        for a in range(d):
            Bm = T[a2, :, a, :]
            if np.abs(Bm).max() > tol:
                E = np.zeros((d, d), complex); E[a2, a] = 1
                A.append(E); B.append(Bm.copy())
    return A, B
dmrg.split_bond_charged = _split_elem

def model(name, p):
    if name == 'sp4':
        import sp4_ed
        return sp4_ed.bond(p * np.pi), sp4_ed.Q2, [0, 3, 1, 2]
    if name == 'su4lam':      # h = P + lam K (Sp(4)-invariant), same line as sp4 up to scale/constant
        import sp4_ed
        P = swap(); K = 4 * PJ[0]
        return (P + p * K).astype(complex), sp4_ed.Q2, [0, 3, 1, 2]
    if name == 'tj3':         # SU(3|1) supersymmetric t-J point (vacancy + 3 hard-core fermion flavours), density 3/4
        import tj3
        return tj3.bond(1.0, 1.0, 0.0), tj3.QF, [1, 2, 3, 0]
    if name == 'tj3h':        # same, density 3/8 (cell 8: one of each flavour + 5 vacancies)
        import tj3
        return tj3.bond(1.0, 1.0, 0.0), tj3.QF, [1, 0, 2, 0, 3, 0, 0, 0]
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
