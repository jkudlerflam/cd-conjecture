"""DMRG on the range-(2p+2) wall-spacing qubit chain of contrib/qubit_wall_spacing_20261207.

H(lam) = lam sum_j |01><01|_{j,j+1} - J sum_j sum_{p in PS} sum_{u<v} |A_{p,uv}><A_{p,uv}|_j,
|A_{p,uv}> = (|w_u w_v> - |w_v w_u>) (x) |01>,  w_{p,u} = 0 1^u 0^{p-1-u}.

Open chain of L = p m + 2 qubits (m cells plus the '01' tail that every exchange term needs), built
as a tenpy MPO with add_multi_coupling (exact Pauli-free word operators: P0, P1, |0><1|, |1><0|).
Initial state: the uniform p-tiling with words cycling through the q = p-1 wall positions.
Also runs the logical SU(q) permutation chain J sum (P - 1) on m sites with the same DMRG settings.

usage: python3 wall_dmrg.py MODE p m chi_max [lam] [PS]
   or: python3 wall_dmrg.py embed p m chi_logical chi_qubit lam
   MODE = qubit | logical ;  PS = comma list of spacings in H (default 3,4)
Writes wall_out/<tag>.json with energy, entropies at all bonds, aligned-cut entropies, <D_j>, chi history.
"""
import sys, os, json, time
import numpy as np
from tenpy.networks.site import Site
from tenpy.linalg import np_conserved as npc
from tenpy.models.lattice import Chain
from tenpy.models.model import CouplingMPOModel, CouplingModel, MPOModel
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'wall_out')
os.makedirs(OUT, exist_ok=True)


def word(p, u):
    return [0] + [1] * u + [0] * (p - 1 - u)


def qubit_site():
    leg = npc.LegCharge.from_trivial(2)
    ops = dict(P0=np.diag([1., 0.]), P1=np.diag([0., 1.]),
               T01=np.array([[0., 1.], [0., 0.]]),   # |0><1|
               T10=np.array([[0., 0.], [1., 0.]]))   # |1><0|
    return Site(leg, ['0', '1'], **ops)


def op_name(out, inn):
    if out == inn:
        return 'P%d' % out
    return 'T%d%d' % (out, inn)


class WallChain(CouplingMPOModel):
    def init_sites(self, model_params):
        return qubit_site()

    def init_terms(self, model_params):
        J = model_params.get('J', 1.)
        lam = model_params.get('lam', 0.)
        PS = model_params.get('PS', (3, 4))
        if lam != 0:
            self.add_multi_coupling(lam, [('P0', 0, 0), ('P1', 1, 0)])
        for p in PS:
            q = p - 1
            for u in range(1, q + 1):
                for v in range(u + 1, q + 1):
                    a = word(p, u) + word(p, v) + [0, 1]
                    b = word(p, v) + word(p, u) + [0, 1]
                    for s, ss in ((a, 1), (b, -1)):
                        for t, st in ((a, 1), (b, -1)):
                            ops = [(op_name(s[k], t[k]), k, 0) for k in range(len(s))]
                            self.add_multi_coupling(-J * ss * st, ops)


def sun_site(q):
    leg = npc.LegCharge.from_trivial(q)
    ops = {}
    for a in range(q):
        for b in range(q):
            m = np.zeros((q, q)); m[a, b] = 1
            ops['E%d%d' % (a, b)] = m
    return Site(leg, [str(i) for i in range(q)], **ops)


class SUqChain(CouplingMPOModel):
    def init_sites(self, model_params):
        return sun_site(model_params['q'])

    def init_terms(self, model_params):
        q = model_params['q']; J = model_params.get('J', 1.)
        for a in range(q):
            for b in range(q):
                self.add_coupling(J, 0, 'E%d%d' % (a, b), 0, 'E%d%d' % (b, a), 1)
        # -J per bond constant omitted from MPO; added to energy below


def embed(psi_log, p, m, M):
    """Exact isometry: logical SU(q) MPS on m sites -> qubit MPS on p m + 2 sites (cells w_a, then '01')."""
    q = p - 1
    words = [word(p, a + 1) for a in range(q)]
    Bs = []
    for k in range(m):
        B = psi_log.get_B(k, 'B').to_ndarray()          # (vL, p, vR)
        cl, _, cr = B.shape
        for t in range(p):
            if t == 0:
                T = np.zeros((cl, 2, cl * q))
                for a in range(q):
                    T[np.arange(cl), words[a][0], np.arange(cl) * q + a] = 1
            elif t < p - 1:
                T = np.zeros((cl * q, 2, cl * q))
                for a in range(q):
                    T[np.arange(cl) * q + a, words[a][t], np.arange(cl) * q + a] = 1
            else:
                T = np.zeros((cl * q, 2, cr))
                for a in range(q):
                    T[np.arange(cl) * q + a, words[a][t], :] = B[:, a, :]
            Bs.append(T)
    for b in (0, 1):
        T = np.zeros((1, 2, 1)); T[0, b, 0] = 1; Bs.append(T)
    Bs = [np.transpose(T, (1, 0, 2)) for T in Bs]          # tenpy from_Bflat wants (p, vL, vR)
    psi = MPS.from_Bflat(M.lat.mps_sites(), Bs, bc='finite', form=None)
    psi.canonical_form()
    return psi


def run_embed(p, m, chi_log, chi_q, lam, PS=(3, 4), J=1.0, sweeps=4):
    """Logical DMRG, exact embedding into the qubit chain, then qubit two-site DMRG with mixer from there."""
    t0 = time.time()
    lo = run('logical', p, m, chi_log, 0.0, PS, J, return_psi=True)
    L = p * m + 2
    M = WallChain(dict(L=L, bc_MPS='finite', bc_x='open', lam=lam, PS=tuple(PS), J=J))
    psi = embed(lo['psi'], p, m, M)
    E_emb = float(M.H_MPO.expectation_value(psi))
    S_emb = psi.entanglement_entropy()
    params = dict(mixer=True, mixer_params=dict(amplitude=1e-5, decay=1.0, disable_after=sweeps - 1), max_trunc_err=1.0,
                  max_E_err=1e-12, min_sweeps=sweeps, max_sweeps=sweeps,
                  trunc_params=dict(chi_max=chi_q, svd_min=1e-12), combine=True)
    eng = dmrg.TwoSiteDMRGEngine(psi, M, params)
    E, _ = eng.run()
    S = psi.entanglement_entropy()
    out = dict(mode='embed', p=p, q=p - 1, m=m, L=L, lam=lam, PS=list(PS), chi_log=chi_log, chi_q=chi_q,
               E_logical_plus_walls=lo['E'] + lam * (m + 1), E_embedded=E_emb, E_after_qubit_dmrg=float(E),
               qubit_sweep_E=list(map(float, eng.sweep_stats['E'])),
               S_aligned_embedded=[float(S_emb[p * k - 1]) for k in range(1, m)],
               S_aligned_after=[float(S[p * k - 1]) for k in range(1, m)], S_all_after=list(map(float, S)),
               max_chi_embedded=int(max(psi.chi)), seconds=round(time.time() - t0, 1))
    tag = 'embed_p%d_m%d_chil%d_chiq%d_lam%g' % (p, m, chi_log, chi_q, lam)
    json.dump(out, open(os.path.join(OUT, tag + '.json'), 'w'), indent=0)
    print(json.dumps({k: v for k, v in out.items() if not k.startswith('S_')}), flush=True)
    return out


def run(mode, p, m, chi_max, lam=0.0, PS=(3, 4), J=1.0, seed=1, return_psi=False):
    q = p - 1
    t0 = time.time()
    if mode == 'qubit':
        L = p * m + 2
        M = WallChain(dict(L=L, bc_MPS='finite', bc_x='open', lam=lam, PS=tuple(PS), J=J))
        bits = []
        for k in range(m):
            bits += word(p, 1 + (k % q))
        bits += [0, 1]
        psi = MPS.from_product_state(M.lat.mps_sites(), bits, bc='finite')
    else:
        L = m
        M = SUqChain(dict(L=L, bc_MPS='finite', bc_x='open', q=q, J=J))
        psi = MPS.from_product_state(M.lat.mps_sites(), [k % q for k in range(m)], bc='finite')
    mpo_chi = max(M.H_MPO.chi)
    info = dict(mode=mode, p=p, q=q, m=m, L=L, lam=lam, PS=list(PS), J=J, chi_max=chi_max, mpo_chi=int(mpo_chi))
    chis = [c for c in (32, 64, 128, 256, 384, 512, 768) if c < chi_max] + [chi_max]
    hist = []
    for c in chis:
        params = dict(mixer=True if c == chis[0] else False, max_E_err=1e-10, max_S_err=1e-7, max_trunc_err=1.0,
                      max_sweeps=30 if c == chis[0] else 12, min_sweeps=3,
                      trunc_params=dict(chi_max=c, svd_min=1e-12), combine=True)
        if c == chis[0]:
            params['mixer_params'] = dict(amplitude=1e-4, decay=2., disable_after=6)
        eng = dmrg.TwoSiteDMRGEngine(psi, M, params)
        E, _ = eng.run()
        S = psi.entanglement_entropy()
        hist.append(dict(chi=c, E=float(E), max_trunc=float(np.max(eng.sweep_stats['max_trunc_err'][-1:])),
                         sweeps=len(eng.sweep_stats['E']), S_mid=float(S[len(S) // 2]), secs=round(time.time() - t0, 1)))
        print(json.dumps(hist[-1]), flush=True)
    S = psi.entanglement_entropy()
    out = dict(info, history=hist, E=hist[-1]['E'], S=list(map(float, S)))
    if mode == 'qubit':
        D = psi.expectation_value_multi_sites(['P0', 'P1'], 0) if False else None
        P0 = psi.expectation_value('P0'); P1 = psi.expectation_value('P1')
        # <D_j> via two-site correlation
        corr = psi.correlation_function('P0', 'P1')
        Dj = [float(corr[j, j + 1]) for j in range(L - 1)]
        out['D'] = Dj
        out['n1'] = list(map(float, P1))
        # aligned cuts: bond after site p*k - 1, k = 1..m-1 is between logical sites k-1 and k
        out['S_aligned'] = [float(S[p * k - 1]) for k in range(1, m)]
        out['wall_count'] = float(sum(Dj))
    else:
        out['E'] = out['E'] - J * (m - 1)
        out['S_aligned'] = list(map(float, S))
    out['seconds'] = round(time.time() - t0, 1)
    tag = '%s_p%d_m%d_chi%d_lam%g_PS%s' % (mode, p, m, chi_max, lam, ''.join(map(str, PS)))
    json.dump(out, open(os.path.join(OUT, tag + '.json'), 'w'), indent=0)
    if return_psi:
        out['psi'] = psi
    return out


if __name__ == '__main__':
    if sys.argv[1] == 'embed':
        p, m, cl, cq, lam = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6])
        run_embed(p, m, cl, cq, lam)
        sys.exit()
    mode, p, m, chi = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    lam = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0
    PS = tuple(int(x) for x in sys.argv[6].split(',')) if len(sys.argv) > 6 else (3, 4)
    o = run(mode, p, m, chi, lam, PS)
    print('E', o['E'], 'secs', o['seconds'], 'mpo_chi', o['mpo_chi'])
