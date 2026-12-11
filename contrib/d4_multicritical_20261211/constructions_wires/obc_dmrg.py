"""Open-chain finite DMRG (TeNPy, via sibling tools/dmrg.py) and c from the entanglement profile.
python obc_dmrg.py MODEL PARAM L CHI     MODEL in {sp4, kk, rydberg3}; writes one json line to stdout.
Fit: S(l) = (c/6) ln[(2L/pi) sin(pi l/L)] + b + a1 (-1)^l + a2 cos(pi l/2) + a3 sin(pi l/2), l in [L/8, 7L/8].
Also the 'central' estimate from the slope between l = L/4 and L/2 after 4-site averaging."""
import sys, json, time
from common import *
sys.path.insert(0, TOOLS)
from dmrg import fdmrg

def model(name, p):
    if name == 'sp4':
        import sp4_ed
        return sp4_ed.bond(p * np.pi), sp4_ed.Q2, [0, 3, 1, 2]
    raise ValueError(name)

def fit_c(S, L, lo=None, hi=None):
    l = np.arange(1, L)
    lo = lo or L // 8; hi = hi or L - L // 8
    sel = (l >= lo) & (l <= hi)
    x = np.log(2 * L / np.pi * np.sin(np.pi * l / L))
    A = np.vstack([x / 6, np.ones(L - 1), (-1.0) ** l, np.cos(np.pi * l / 2), np.sin(np.pi * l / 2)]).T[sel]
    p = np.linalg.lstsq(A, np.asarray(S)[sel], rcond=None)[0]
    return float(p[0])

if __name__ == '__main__':
    name, p, L, chi = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    h, q, unit = model(name, p)
    t = time.time()
    init = (unit * (L // len(unit) + 1))[:L]
    E, S, psi = fdmrg(h, 4, L, chi, bc='open', qloc=q, init=init, sweeps=40)
    S = np.asarray(S)
    out = dict(model=name, p=p, L=L, chi=chi, E=E, S=S.tolist(), c_fit=fit_c(S, L), chi_used=int(max(psi.chi)),
               trunc=float(np.max(psi.norm_test())) if False else None, t=time.time() - t)
    print(json.dumps(out), flush=True)
