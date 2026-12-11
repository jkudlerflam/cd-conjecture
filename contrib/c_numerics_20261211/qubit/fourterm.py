"""Four-term nearest-neighbour qubit chain H(delta, h) in the real frame, tenpy DMRG / iDMRG.

Physical: H = sum_j [((1+d)/2) X_j Y_{j+1} + ((1-d)/2) Y_j X_{j+1} + Z_j Z_{j+1}] - h sum_j Z_j.
Real frame (rotate site j about Z by j pi/2; checked against dense ED of the physical Pauli
Hamiltonian by `python3 fourterm.py check`):
   bond j: Jx_j X X + Jy_j Y Y + Z Z,  Jx_j = (d + (-1)^j)/2,  Jy_j = (d - (-1)^j)/2
   = (-1)^j (S+S+ + S-S-) + d (S+S- + S-S+) + Z Z  (S+ = |up><down|), field -h Z on every site.
Z2 parity prod Z is conserved (tenpy conserve='parity'); the gauge leaves entanglement unchanged.

usage:
  python3 fourterm.py check
  python3 fourterm.py finite  DELTA H L PARITY CHI1,CHI2,...     (PARITY 0 or 1: fills by product state)
  python3 fourterm.py idmrg   DELTA H CHI1,CHI2,...
Results to fourterm_out/*.json.
"""
import sys, os, json, time
import numpy as np
from tenpy.networks.site import SpinHalfSite
from tenpy.models.model import CouplingMPOModel
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'fourterm_out'); os.makedirs(OUT, exist_ok=True)


class FourTerm(CouplingMPOModel):
    def init_sites(self, mp):
        return SpinHalfSite(conserve=mp.get('conserve', 'parity'))

    def init_terms(self, mp):
        d = mp['delta']; h = mp['h']
        L = mp['L']; fin = mp['bc_MPS'] == 'finite'
        nb = L - 1 if fin else L
        stag = np.array([(-1.) ** j for j in range(nb)])
        self.add_onsite(-h, 0, 'Sigmaz')
        self.add_coupling(stag, 0, 'Sp', 0, 'Sp', 1)
        self.add_coupling(stag, 0, 'Sm', 0, 'Sm', 1)
        self.add_coupling(d, 0, 'Sp', 0, 'Sm', 1, plus_hc=True)
        self.add_coupling(1., 0, 'Sigmaz', 0, 'Sigmaz', 1)


def dense_check(delta=0.125, h=1.755, L=8):
    X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1]).astype(complex)
    I = np.eye(2)
    def op(o, j):
        m = np.array([[1.]])
        for k in range(L):
            m = np.kron(m, o if k == j else I)
        return m
    a, b = (1 + delta) / 2, (1 - delta) / 2
    Hp = sum(a * op(X, j) @ op(Y, j + 1) + b * op(Y, j) @ op(X, j + 1) + op(Z, j) @ op(Z, j + 1) for j in range(L - 1)) \
        - h * sum(op(Z, j) for j in range(L))
    Hr = sum(((delta + (-1) ** j) / 2) * op(X, j) @ op(X, j + 1) + ((delta - (-1) ** j) / 2) * op(Y, j) @ op(Y, j + 1)
             + op(Z, j) @ op(Z, j + 1) for j in range(L - 1)) - h * sum(op(Z, j) for j in range(L))
    e1 = np.linalg.eigvalsh(Hp); e2 = np.linalg.eigvalsh(Hr)
    # tenpy MPO energy of a random state vs dense real-frame
    M = FourTerm(dict(L=L, bc_MPS='finite', bc_x='open', delta=delta, h=h, conserve=None))
    rng = np.random.default_rng(0)
    v = rng.normal(size=2 ** L); v /= np.linalg.norm(v)
    psi = MPS.from_full(M.lat.mps_sites(), __import__('tenpy').linalg.np_conserved.Array.from_ndarray_trivial(
        v.reshape((2,) * L), labels=['p%d' % i for i in range(L)]), bc='finite')
    # tenpy SpinHalfSite basis: index 0 = up (Z=+1), same as ours
    Ev = float(M.H_MPO.expectation_value(psi))
    return dict(max_spectrum_diff_physical_vs_real=float(np.abs(e1 - e2).max()),
                mpo_vs_dense=float(abs(Ev - v @ Hr.real @ v)))


def finite(delta, h, L, parity, chis):
    M = FourTerm(dict(L=L, bc_MPS='finite', bc_x='open', delta=delta, h=h))
    init = ['up'] * L
    if parity:
        init[L // 2] = 'down'
    psi = MPS.from_product_state(M.lat.mps_sites(), init, bc='finite')
    t0 = time.time(); rec = []
    for i, c in enumerate(chis):
        p = dict(mixer=(i == 0), max_E_err=1e-10, max_S_err=1e-6, min_sweeps=4, max_sweeps=24 if i == 0 else 10,
                 trunc_params=dict(chi_max=c, svd_min=1e-12), combine=True)
        if i == 0:
            p['mixer_params'] = dict(amplitude=1e-3, decay=1.5, disable_after=10)
        eng = dmrg.TwoSiteDMRGEngine(psi, M, p)
        E, _ = eng.run()
        S = psi.entanglement_entropy()
        r = dict(chi=c, E=float(E), S=list(map(float, S)), sweeps=len(eng.sweep_stats['E']),
                 last_dE=float(abs(eng.sweep_stats['E'][-1] - eng.sweep_stats['E'][-2])) if len(eng.sweep_stats['E']) > 1 else None,
                 max_trunc=float(eng.sweep_stats['max_trunc_err'][-1]), secs=round(time.time() - t0, 1))
        rec.append(r)
        print(json.dumps({k: v for k, v in r.items() if k != 'S'}), 'Smid', S[L // 2 - 1], flush=True)
        json.dump(dict(delta=delta, h=h, L=L, parity=parity, runs=rec),
                  open(os.path.join(OUT, 'finite_d%g_h%g_L%d_P%d.json' % (delta, h, L, parity)), 'w'))
    return rec


def idmrg(delta, h, chis, tag=''):
    M = FourTerm(dict(L=4, bc_MPS='infinite', bc_x='periodic', delta=delta, h=h))
    psi = MPS.from_product_state(M.lat.mps_sites(), ['up', 'up', 'up', 'down'], bc='infinite')
    t0 = time.time(); rec = []
    for i, c in enumerate(chis):
        p = dict(mixer=True, mixer_params=dict(amplitude=1e-5, decay=1.5, disable_after=40),
                 max_E_err=1e-11, max_S_err=1e-6, min_sweeps=30, max_sweeps=200 if i == 0 else 120,
                 trunc_params=dict(chi_max=c, svd_min=1e-13), combine=True)
        eng = dmrg.TwoSiteDMRGEngine(psi, M, p)
        E, _ = eng.run()
        S = psi.entanglement_entropy()
        xi = psi.correlation_length(charge_sector=0)
        try:
            xi_all = float(psi.correlation_length())
        except Exception:
            xi_all = None
        r = dict(chi=c, E=float(E), S=list(map(float, S)), xi_parity_even=float(xi), xi_any=xi_all,
                 chi_actual=list(map(int, psi.chi)), sweeps=len(eng.sweep_stats['E']), secs=round(time.time() - t0, 1))
        rec.append(r); print(json.dumps(r), flush=True)
        json.dump(dict(delta=delta, h=h, runs=rec), open(os.path.join(OUT, 'idmrg_d%g_h%g%s.json' % (delta, h, tag)), 'w'))
    return rec


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'check':
        print(dense_check())
    elif mode == 'finite':
        finite(float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]),
               [int(x) for x in sys.argv[6].split(',')])
    elif mode == 'idmrg':
        idmrg(float(sys.argv[2]), float(sys.argv[3]), [int(x) for x in sys.argv[4].split(',')],
              sys.argv[5] if len(sys.argv) > 5 else '')
