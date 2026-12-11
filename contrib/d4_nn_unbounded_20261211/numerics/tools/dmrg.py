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


def split_bond_charged(h, d, qloc, tol=1e-12):
    """Split h = sum A_n (x) B_n with each A_n of definite charge change (qloc: d x m integer charges)."""
    q = np.asarray(qloc).reshape(d, -1)
    T = np.asarray(h, complex).reshape(d, d, d, d)
    A, B = [], []
    deltas = {}
    for a2 in range(d):
        for a in range(d):
            deltas.setdefault(tuple(q[a2] - q[a]), []).append((a2, a))
    for dl, pairs in deltas.items():
        mask = np.zeros((d, d), bool)
        for a2, a in pairs:
            mask[a2, a] = True
        Tm = T * mask[:, None, :, None]
        if np.abs(Tm).max() < tol:
            continue
        M = Tm.transpose(0, 2, 1, 3).reshape(d * d, d * d)
        U, s, Vh = np.linalg.svd(M)
        for n in np.nonzero(s > tol * max(1, s[0]))[0]:
            A.append((U[:, n] * np.sqrt(s[n])).reshape(d, d)); B.append((Vh[n, :] * np.sqrt(s[n])).reshape(d, d))
    # check reconstruction (fails if h does not conserve the charges)
    R = sum(np.kron(a, b) for a, b in zip(A, B))
    assert np.allclose(R, h, atol=1e-10), 'bond does not conserve the given charges'
    return A, B


def separate_onsite(h, d):
    """h = h_conn + o1 (x) 1 + 1 (x) o2 - c (h_conn with zero partial traces).  Returns h_conn, o1, o2, c."""
    T = np.asarray(h, complex).reshape(d, d, d, d)
    o1 = np.einsum('abcb->ac', T) / d
    o2 = np.einsum('abad->bd', T) / d
    c = float(np.real(np.trace(np.asarray(h)))) / d ** 2
    I = np.eye(d)
    hc = np.asarray(h, complex) - np.kron(o1, I) - np.kron(I, o2) + c * np.eye(d * d)
    return hc, o1, o2, c


class BondModel(CouplingModel, MPOModel):
    """MPO for sum_bonds h.  Energies from this MPO must be corrected by -const per bond (self.const)."""
    def __init__(self, h, d, L, bc='open', bc_MPS='finite', qloc=None):
        hc, o1, o2, c = separate_onsite(h, d)
        self.const = c
        A, B = split_bond(hc, d) if qloc is None else split_bond_charged(hc, d, qloc)
        ops = {'O1': o1, 'O2': o2}
        for n, (a, b) in enumerate(zip(A, B)):
            ops[f'A{n}'] = a; ops[f'B{n}'] = b
        if qloc is None:
            leg = npc.LegCharge.from_trivial(d)
        else:
            q = np.asarray(qloc).reshape(d, -1)
            leg = npc.LegCharge.from_qflat(npc.ChargeInfo([1] * q.shape[1]), q)
        site = Site(leg, [str(i) for i in range(d)], sort_charge=False, **ops)
        lat = Chain(L, site, bc=bc, bc_MPS=bc_MPS)
        CouplingModel.__init__(self, lat)
        for n in range(len(A)):
            self.add_coupling(1.0, 0, f'A{n}', 0, f'B{n}', 1)
        finite_open = (bc_MPS == 'finite' and bc == 'open')
        for i in range(L):
            if np.abs(o1).max() > 1e-14 and (i < L - 1 or not finite_open):
                self.add_onsite_term(1.0, i, 'O1')
            if np.abs(o2).max() > 1e-14 and (i > 0 or not finite_open):
                self.add_onsite_term(1.0, i, 'O2')
        self.nbonds = (L - 1) if finite_open else L
        MPOModel.__init__(self, lat, self.calc_H_MPO())
        self.site = site


def _init_psi(M, d, L, bc, seed=0, init=None):
    if init is not None:   # product state of basis labels (needed with charges)
        return MPS.from_product_state(M.lat.mps_sites(), [int(x) for x in init], bc=bc, dtype=complex)
    rng = np.random.default_rng(seed)
    # random product state (complex) to avoid symmetry traps
    states = []
    for i in range(L):
        v = rng.normal(size=d) + 1j * rng.normal(size=d)
        states.append(v / np.linalg.norm(v))
    return MPS.from_product_state(M.lat.mps_sites(), states, bc=bc, dtype=complex)


def idmrg_scan(h, d, chis, cell=2, seed=0, max_sweeps=200, min_sweeps=20, verbose=False, psi=None, qloc=None, init=None,
               mixer_all=False, inits=None):
    """iDMRG at increasing chi, warm-started.  Random complex product starts were found to trap TenPy's iDMRG in
    high-energy states (calibration, README), so the default is to try basis product states (all-a for each a, plus
    any given in `inits`) at the first chi and keep the lowest energy."""
    if qloc is not None and init is not None:
        # make the charge per unit cell zero: q' = cell*q - Q_cell (avoids growing virtual charges in iMPS)
        q = np.asarray(qloc, int).reshape(d, -1)
        Qc = q[np.asarray(init, int)].sum(axis=0)
        qloc = cell * q - Qc[None, :]
    M = BondModel(h, d, cell, bc='periodic', bc_MPS='infinite', qloc=qloc)

    def run(psi, chi, first):
        pars = dict(trunc_params=dict(chi_max=chi, svd_min=1e-12), mixer=first or mixer_all, max_E_err=1e-11,
                    max_S_err=1e-7, max_sweeps=max_sweeps, min_sweeps=min_sweeps)
        info = dmrg.run(psi, M, pars)
        return float(np.real(M.H_MPO.expectation_value(psi))) - M.const, info

    if psi is None:
        starts = [init] if init is not None else ([[a] * cell for a in range(d)] + [([0, d - 1] * cell)[:cell]] + list(inits or []))
        best = None
        for st in starts:
            p = _init_psi(M, d, cell, 'infinite', seed, st)
            e, info = run(p, chis[0], True)
            if verbose:
                print('start', st, e, flush=True)
            if best is None or e < best[0]:
                best = (e, p, info)
        psi = best[1]
        first_done = best
    else:
        first_done = None
    rows = []
    for ic, chi in enumerate(chis):
        if ic == 0 and first_done is not None:
            e, info = first_done[0], first_done[2]
        else:
            e, info = run(psi, chi, ic == 0)
        S = psi.entanglement_entropy()
        try:
            xi = psi.correlation_length()
        except Exception:
            xi = np.nan
        rows.append(dict(chi=chi, e=e, e_dmrg=float(np.real(info['E'])) - M.const, S=[float(x) for x in S],
                         Smean=float(np.mean(S)), xi=float(xi)))
        if verbose:
            print(rows[-1]['chi'], rows[-1]['e'], rows[-1]['Smean'], rows[-1]['xi'], flush=True)
    return rows, psi


def fit_fes(rows, last=4):
    """6 x slope of S vs ln xi.  Rows whose energy is above that of a smaller chi (failed convergence) are dropped."""
    r = []
    for x in rows:
        if not (np.isfinite(x['xi']) and x['xi'] > 0):
            continue
        if r and x['e'] > min(y['e'] for y in r) + 1e-9:
            print('fit_fes: dropping chi', x['chi'], 'energy', x['e'], 'above smaller-chi energy')
            continue
        r.append(x)
    lx = np.log([x['xi'] for x in r]); S = np.array([x['Smean'] for x in r])
    slopes = [6 * (S[i + 1] - S[i]) / (lx[i + 1] - lx[i]) for i in range(len(r) - 1)]
    k = min(last, len(r))
    p = np.polyfit(lx[-k:], S[-k:], 1)
    return 6 * p[0], slopes


def fdmrg(h, d, L, chi, bc='open', seed=0, sweeps=30, psi=None, chi_ramp=None, qloc=None, init=None):
    M = BondModel(h, d, L, bc=bc, bc_MPS='finite', qloc=qloc)
    if psi is None:
        psi = _init_psi(M, d, L, 'finite', seed, init)
    ramp = chi_ramp or {0: min(chi, 32), 4: min(chi, 96), 8: chi}
    pars = dict(trunc_params=dict(chi_max=chi, svd_min=1e-12), chi_list=ramp, mixer=True,
                max_E_err=1e-11, max_S_err=1e-7, max_sweeps=sweeps, min_sweeps=10)
    info = dmrg.run(psi, M, pars)
    return float(np.real(info['E'])) - M.const * M.nbonds, psi.entanglement_entropy(), psi


def cc_fit_obc(S, L, cut=2):
    """Fit S(l) = (c/6) ln[(2L/pi) sin(pi l/L)] + b + alternating term, l = 1..L-1 (bond l between site l-1 and l).
    Returns c.  Open boundaries: biased (see README); report only next to boundary-free estimators."""
    l = np.arange(1, L)
    xl = np.log(2 * L / np.pi * np.sin(np.pi * l / L))
    sel = (l >= cut) & (l <= L - cut)
    A = np.vstack([xl[sel] / 6, np.ones(sel.sum()), (-1.0) ** l[sel]]).T
    p = np.linalg.lstsq(A, np.asarray(S)[sel], rcond=None)[0]
    return p[0]
