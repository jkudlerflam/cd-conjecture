"""TeNPy wrappers for a generic nearest-neighbour bond h (d^2 x d^2, basis |a>|b>).

  idmrg_scan(h, d, chis, cell)   -> list of dicts (chi, e, S per bond, xi) for finite-entanglement scaling
  fdmrg(h, d, L, chi, bc)        -> energy and S(l) on an open ('open') or periodic ('periodic') chain
  fit_fes(rows)                  -> c from S = (c/6) ln xi + b over the last rows (and consecutive slopes)

The bond is split as h = sum_n A_n (x) B_n by SVD; no symmetries are used (generic bonds).
"""
import os, warnings
os.environ.setdefault('OMP_NUM_THREADS', '2')
import numpy as np
import logging
logging.getLogger('tenpy').setLevel(logging.ERROR)
from tenpy.networks.site import Site
from tenpy.networks.mps import MPS
from tenpy.linalg import np_conserved as npc
from tenpy.models.lattice import Chain
from tenpy.models.model import CouplingModel, MPOModel
from tenpy.algorithms import dmrg

warnings.filterwarnings('ignore')


def split_bond(h, d, tol=1e-12):
    T = np.asarray(h, complex).reshape(d, d, d, d)          # (a', b', a, b)
    M = T.transpose(0, 2, 1, 3).reshape(d * d, d * d)       # (a' a), (b' b)
    U, s, Vh = np.linalg.svd(M)
    keep = s > tol * max(1, s[0])
    A = [(U[:, n] * np.sqrt(s[n])).reshape(d, d) for n in np.nonzero(keep)[0]]
    B = [(Vh[n, :] * np.sqrt(s[n])).reshape(d, d) for n in np.nonzero(keep)[0]]
    return A, B


class BondModel(CouplingModel, MPOModel):
    def __init__(self, h, d, L, bc='open', bc_MPS='finite'):
        A, B = split_bond(h, d)
        ops = {}
        for n, (a, b) in enumerate(zip(A, B)):
            ops[f'A{n}'] = a; ops[f'B{n}'] = b
        leg = npc.LegCharge.from_trivial(d)
        site = Site(leg, [str(i) for i in range(d)], sort_charge=False, **ops)
        lat = Chain(L, site, bc=bc, bc_MPS=bc_MPS)
        CouplingModel.__init__(self, lat)
        for n in range(len(A)):
            self.add_coupling(1.0, 0, f'A{n}', 0, f'B{n}', 1)
        MPOModel.__init__(self, lat, self.calc_H_MPO())
        self.site = site


def _init_psi(M, d, L, bc, seed=0):
    rng = np.random.default_rng(seed)
    # random product state (complex) to avoid symmetry traps
    states = []
    for i in range(L):
        v = rng.normal(size=d) + 1j * rng.normal(size=d)
        states.append(v / np.linalg.norm(v))
    return MPS.from_product_state(M.lat.mps_sites(), states, bc=bc, dtype=complex)


def idmrg_scan(h, d, chis, cell=2, seed=0, max_sweeps=200, min_sweeps=20, verbose=False, psi=None):
    M = BondModel(h, d, cell, bc='periodic', bc_MPS='infinite')
    if psi is None:
        psi = _init_psi(M, d, cell, 'infinite', seed)
    rows = []
    for chi in chis:
        pars = dict(trunc_params=dict(chi_max=chi, svd_min=1e-12), mixer=True, max_E_err=1e-11, max_S_err=1e-7,
                    max_sweeps=max_sweeps, min_sweeps=min_sweeps)
        info = dmrg.run(psi, M, pars)
        S = psi.entanglement_entropy()
        try:
            xi = psi.correlation_length()
        except Exception:
            xi = np.nan
        rows.append(dict(chi=chi, e=float(np.real(info['E'])), S=[float(x) for x in S], Smean=float(np.mean(S)), xi=float(xi)))
        if verbose:
            print(rows[-1]['chi'], rows[-1]['e'], rows[-1]['Smean'], rows[-1]['xi'], flush=True)
    return rows, psi


def fit_fes(rows, last=4):
    r = [x for x in rows if np.isfinite(x['xi']) and x['xi'] > 0]
    lx = np.log([x['xi'] for x in r]); S = np.array([x['Smean'] for x in r])
    slopes = [6 * (S[i + 1] - S[i]) / (lx[i + 1] - lx[i]) for i in range(len(r) - 1)]
    k = min(last, len(r))
    p = np.polyfit(lx[-k:], S[-k:], 1)
    return 6 * p[0], slopes


def fdmrg(h, d, L, chi, bc='open', seed=0, sweeps=30, psi=None, chi_ramp=None):
    M = BondModel(h, d, L, bc=bc, bc_MPS='finite')
    if psi is None:
        psi = _init_psi(M, d, L, 'finite', seed)
    ramp = chi_ramp or {0: min(chi, 32), 4: min(chi, 96), 8: chi}
    pars = dict(trunc_params=dict(chi_max=chi, svd_min=1e-12), chi_list=ramp, mixer=True,
                max_E_err=1e-11, max_S_err=1e-7, max_sweeps=sweeps, min_sweeps=10)
    info = dmrg.run(psi, M, pars)
    return float(np.real(info['E'])), psi.entanglement_entropy(), psi


def cc_fit_obc(S, L, cut=2):
    """Fit S(l) = (c/6) ln[(2L/pi) sin(pi l/L)] + b + alternating term, l = 1..L-1 (bond l between site l-1 and l).
    Returns c.  Open boundaries: biased (see README); report only next to boundary-free estimators."""
    l = np.arange(1, L)
    xl = np.log(2 * L / np.pi * np.sin(np.pi * l / L))
    sel = (l >= cut) & (l <= L - cut)
    A = np.vstack([xl[sel] / 6, np.ones(sel.sum()), (-1.0) ** l[sel]]).T
    p = np.linalg.lstsq(A, np.asarray(S)[sel], rcond=None)[0]
    return p[0]
