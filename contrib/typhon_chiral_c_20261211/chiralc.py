"""Central charge of the chiral d = 8 members at small coupling: DMRG on a Fermi-point-exact leg proxy that carries
the actual t^14 vertex.

Model (see README.md for the derivation).  One spinless lattice fermion f_{l,x} per Fermi pair ("leg" l = 0..F-1)
per cell x.  Leg l is the pocket [k_L, k_R] of the member (pairing: L points ascending with R points descending,
checked against the band index of the exact symbol h(k)).  Its band
    eps_l(k) = (cos kap - cos h)(-a + B sin kap),  kap = k - m,  m, h = centre and half-width of the pocket,
has zeros exactly at the member's k_L, k_R and slopes exactly v_L, v_R (range-2 complex hopping).
Each orbital i of the member is represented on the slow sector by
    D_i(x) = sum_l [alpha_il f_{l,x} + beta_il f_{l,x+1}],   alpha + beta e^{i k_a} = u_a[i]  (a = L, R of leg l),
so D_i(x) has exactly the member's Bloch amplitudes at every Fermi point.  The interaction is every one-cell
two-body monomial of the exact t^14 junction H4 (nscaling/data/model_chiralrail_n*.json) with c_{y,i} -> D_i(x);
cross-junction monomials are dropped (<= 1e-6 of the projected vertex, velocity_scaling claim 4).  Its Fermi-point
vertex equals the member's one-cell projected vertex identically (checked numerically by `check`).
Units: H / (t^12 |T00| vbar), vbar = mean |v_a|; interaction prefactor t^2/vbar with t = sqrt(lam / C), C = max
dimensionless projected vertex per t^2 (nscaling table 2), so lam is the one-loop dimensionless coupling.
HF: by default (--hf sub) the first-order Hartree-Fock self-energy of the proxy interaction in the free Fermi sea is
subtracted, so the Fermi points stay at the bare k_a to first order (the regime t < t_HF of velocity_scaling).

Usage (from the repo root or src/):
  python chiralc.py check --out OUT.json                       # smoke checks (vertex, C, lam_c, MPO vs ED, free DMRG)
  python chiralc.py run FERMI MODEL --L 128 --lams 0,0.3,0.1 --chis 64,128,256 --out OUT.jsonl [--hf sub|raw]
"""
import argparse, copy, json, os, sys, time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
C = HERE.parent
sys.path.insert(0, str(C / "d8_fragility_20261211" / "rg"))
sys.path.insert(0, str(C / "c_numerics_20261211" / "pipeline"))
from apply import load_fermi, model_terms  # noqa: E402
from fragility import wrap  # noqa: E402

NS = C / "d8_chiral_stability_20261211" / "nscaling" / "data"


# ----------------------------------------------------------------------------------------------- proxy construction
def symbol(md, fd):
    n = int(md["n"])
    T = np.array(md["T_over_absT00"], float)
    u = float(fd["u_over_absT00"])
    chi = float(fd["chi_over_absT00"])
    M = u * np.eye(n, dtype=complex)
    for i in range(n - 1):
        M[i, i + 1] = 1j * chi
        M[i + 1, i] = -1j * chi
    return lambda k: np.exp(1j * k) * T + M + np.exp(-1j * k) * T.T


def build(fermi_path, model_path):
    fs, fd = load_fermi(str(fermi_path))
    two, three, md = model_terms(str(model_path))
    assert not three
    n = int(md["n"])
    P = fs.P
    k, v, u = fs.k, fs.v, fs.u
    Ls = sorted([a for a in range(P) if v[a] < 0], key=lambda a: k[a])
    Rs = sorted([a for a in range(P) if v[a] > 0], key=lambda a: -k[a])
    assert len(Ls) == len(Rs)
    F = len(Ls)
    legs = list(zip(Ls, Rs))
    # band-index diagnostic from the exact symbol (double precision is enough to identify the band)
    h = symbol(md, fd)
    band_idx, resid = [], []
    for a in range(P):
        E, Q = np.linalg.eigh(h(k[a]))
        band_idx.append(int(np.argmin(np.abs(E))))
        resid.append(float(np.linalg.norm(h(k[a]) @ u[a])))
    vbar = float(np.mean(np.abs(v)))
    leg_info, one_band = [], []
    for l, (aL, aR) in enumerate(legs):
        kL, kR, vL, vR = k[aL], k[aR], v[aL], v[aR]
        w = (kR - kL) % (2 * np.pi)
        m, hw = kL + w / 2, w / 2
        A = (vR - vL) / (2 * np.sin(hw))
        B = -(vR + vL) / (2 * np.sin(hw) ** 2)
        assert A > abs(B), (A, B)
        eps0 = A * np.cos(hw)
        t1 = (-A / 2 + 0.5j * B * np.cos(hw)) * np.exp(-1j * m)
        t2 = -0.25j * B * np.exp(-2j * m)
        epsf = lambda q: eps0 + 2 * np.real(t1 * np.exp(1j * q) + t2 * np.exp(2j * q))
        dq = 1e-6
        chk = [abs(epsf(kL)), abs(epsf(kR)), abs((epsf(kL + dq) - epsf(kL - dq)) / (2 * dq) - vL) / abs(vL),
               abs((epsf(kR + dq) - epsf(kR - dq)) / (2 * dq) - vR) / abs(vR)]
        assert max(chk[:2]) < 1e-12 * vbar and max(chk[2:]) < 1e-5, chk
        # proxy units: divide by vbar
        one_band += [(eps0 / vbar, l, l, 0), (t1 / vbar, l, l, 1), (np.conj(t1) / vbar, l, l, -1),
                     (t2 / vbar, l, l, 2), (np.conj(t2) / vbar, l, l, -2)]
        leg_info.append(dict(leg=l, L=int(aL), R=int(aR), kL=float(kL), kR=float(kR), vL=float(vL), vR=float(vR),
                             centre=float(wrap(m)), halfwidth=float(hw), filling=float(w / (2 * np.pi)),
                             band_index=[band_idx[aL], band_idx[aR]]))
    # D_i(x) = sum_mu A[i, mu] f_mu,  mu = (delta, leg) -> column delta*F + leg
    modes = [(d, l) for d in (0, 1) for l in range(F)]
    Amat = np.zeros((n, 2 * F), complex)
    for l, (aL, aR) in enumerate(legs):
        eL, eR = np.exp(1j * k[aL]), np.exp(1j * k[aR])
        beta = (u[aL] - u[aR]) / (eL - eR)
        alpha = u[aL] - beta * eL
        Amat[:, l] = alpha
        Amat[:, F + l] = beta
    cell = lambda t: {m_[0] for m_ in t[1:]}
    # right-cell monomials (tier 0 and its partners; left-cell ones are <= 4e-5 |T00|, cross-junction <= 0.12 |T00|,
    # against 6e7 (n = 2) and 7e16 (n = 3) for tier 0), all taken at cell x+1 -> D(x) (translation)
    onecell = [t for t in two if cell(t) == {1}]
    shifted = [(W, (0, p[1]), (0, q[1]), (0, r[1]), (0, s[1])) for W, p, q, r, s in onecell]
    K = np.zeros((2 * F,) * 4, complex)
    for W, p, q, r, s in onecell:
        K += W * np.einsum('m,n,r,s->mnrs', Amat[p[1]].conj(), Amat[q[1]].conj(), Amat[r[1]], Amat[s[1]])
    Kc = K - K.transpose(1, 0, 2, 3) - K.transpose(0, 1, 3, 2) + K.transpose(1, 0, 3, 2)
    herm = float(np.abs(Kc - Kc.transpose(2, 3, 0, 1).conj()).max() / np.abs(Kc).max())
    Kc = 0.5 * (Kc + Kc.transpose(2, 3, 0, 1).conj())
    tol = 1e-13 * np.abs(Kc).max()
    two_lat = []  # (coef per t^2 in |T00| units, mu, nu, rho, sigma), canonical mu<nu, rho<sigma
    M2 = 2 * F
    for a_ in range(M2):
        for b_ in range(a_ + 1, M2):
            for c_ in range(M2):
                for d_ in range(c_ + 1, M2):
                    if abs(Kc[a_, b_, c_, d_]) > tol:
                        two_lat.append((complex(Kc[a_, b_, c_, d_]), modes[a_], modes[b_], modes[c_], modes[d_]))
    # translate every term so that its leftmost cell is 0 (Sum_x is unchanged in the bulk; this fixes the open-chain
    # convention so that tenpy's add_multi_coupling and the explicit ED include the same boundary occurrences)
    two_unshifted = list(two_lat)
    acc = {}
    for W, *ms in two_lat:
        d0 = min(m_[0] for m_ in ms)
        key = tuple((m_[0] - d0, m_[1]) for m_ in ms)
        acc[key] = acc.get(key, 0) + W
    two_lat = [(complex(W), *key) for key, W in acc.items() if abs(W) > tol]
    # first-order HF one-body of two_lat in the free leg Fermi seas: (coef per t^2, l1, l2, d) for f+_{l1,y} f_{l2,y+d}
    def g(l, d):
        kL = leg_info[l]["kL"]
        w = 2 * leg_info[l]["halfwidth"]
        return w / (2 * np.pi) if d == 0 else np.exp(1j * kL * d) * (np.exp(1j * w * d) - 1) / (2j * np.pi * d)
    corr = lambda m1, m2: g(m1[1], m2[0] - m1[0]) if m1[1] == m2[1] else 0.0
    hf = {}
    def addhf(c, m1, m2):
        key = (m1[1], m2[1], m2[0] - m1[0])
        hf[key] = hf.get(key, 0) + c
    for W, mu, nu, rho, sg in two_lat:
        addhf(W * corr(nu, rho), mu, sg)
        addhf(W * corr(mu, sg), nu, rho)
        addhf(-W * corr(nu, sg), mu, rho)
        addhf(-W * corr(mu, rho), nu, sg)
    hf_list = [(complex(c), l1, l2, d) for (l1, l2, d), c in hf.items() if abs(c) > 1e-14 * max(abs(x) for x in hf.values())]
    # proxy first-order HF shift of each Fermi point, per t^2 (rad), and its spread over points
    dk = []
    for a in range(P):
        l = [i for i, (x, y) in enumerate(legs) if a in (x, y)][0]
        de = sum(c * np.exp(1j * k[a] * d) for c, l1, l2, d in hf_list if l1 == l and l2 == l)
        dk.append(float(-np.real(de) / v[a]))
    # vertex checks
    U = np.zeros((P, F), complex)
    for l, (aL, aR) in enumerate(legs):
        U[aL, l] = U[aR, l] = 1.0
    fs_lat = copy.copy(fs)
    fs_lat.u = U
    G_all = fs.gamma_from_twobody(two)
    G_one = fs.gamma_from_twobody(shifted)
    G_lat = fs_lat.gamma_from_twobody(two_unshifted)
    G_lat_sh = fs_lat.gamma_from_twobody(two_lat)
    Dall = np.abs(fs.dimless(G_all))
    Cmask = float(np.abs(fs.dimless(np.where(fs.mis < fs.Lambda, G_all, 0))).max())
    msk = fs.mis < fs.Lambda
    Clat = float(np.abs(fs.dimless(np.where(msk, G_lat, 0))).max())
    checks = dict(C_masked=Cmask, C_all=float(Dall.max()), C_lattice_masked=Clat,
                  rel_lat_vs_rightcell=float(np.abs(fs.dimless(G_lat - G_one)).max() / Dall.max()),
                  # full H4 at the same reference cell differs per entry by the phase e^{i q} of the x -> x+1 shift;
                  # compare moduli on the kept (mis < Lambda) entries
                  rel_abs_lat_vs_full_kept=float(np.abs(np.abs(fs.dimless(G_lat_sh)) - np.abs(fs.dimless(G_all)))[msk].max()
                                                 / Dall.max()),
                  max_abs_two_coef_per_t2=float(max(abs(x[0]) for x in two_lat)),
                  max_abs_hf_coef_per_t2=float(max(abs(x[0]) for x in hf_list)),
                  K_hermiticity_rel=herm, symbol_residual_max=max(resid),
                  pairing_same_band=all(li["band_index"][0] == li["band_index"][1] for li in leg_info))
    sw = fs.switch[fs.switch > 0]
    info = dict(member=fd["name"], n=n, F=F, P=P, k=k.tolist(), v=v.tolist(), vbar=vbar, Lambda=float(fs.Lambda),
                l_last_switch=float(sw.max()) if len(sw) else 0.0, legs=leg_info, n_two_lat=len(two_lat),
                n_onecell_monomials=len(onecell), n_hf_terms=len(hf_list), proxy_hf_dk_per_t2=dk,
                checks=checks)
    return dict(info=info, fs=fs, G_all=G_all, one_band=one_band, two_lat=two_lat, hf=hf_list, F=F)


def scaled_terms(P, lam, hf_mode="sub"):
    C_ = P["info"]["checks"]["C_masked"]
    t = float(np.sqrt(lam / C_)) if lam > 0 else 0.0
    s = t * t / P["info"]["vbar"]
    one = list(P["one_band"])
    two = []
    if s > 0:
        two = [(W * s, *m) for W, *m in P["two_lat"]]
        if hf_mode == "sub":
            one += [(-c * s, l1, l2, d) for c, l1, l2, d in P["hf"]]
    # merge one-body
    acc = {}
    for c, l1, l2, d in one:
        acc[(l1, l2, d)] = acc.get((l1, l2, d), 0) + c
    one = [(c, *key) for key, c in acc.items() if abs(c) > 1e-15]
    return t, one, two


# ----------------------------------------------------------------------------------------------- tenpy model
def tenpy_model(F, L, one, two, bc_MPS="finite"):
    from tenpy.models.model import CouplingMPOModel
    from tenpy.models.lattice import Lattice
    from tenpy.networks.site import FermionSite

    class Proxy(CouplingMPOModel):
        def init_lattice(self, p):
            site = FermionSite(conserve="N")
            return Lattice([L], [site] * F, bc="open", bc_MPS=bc_MPS)

        def init_terms(self, p):
            for c, l1, l2, d in one:
                if l1 == l2 and d == 0:
                    assert abs(np.imag(c)) < 1e-12 * max(1.0, abs(c))
                    self.add_onsite(float(np.real(c)), l1, "N")
                else:
                    self.add_coupling(complex(c), l1, "Cd", l2, "C", d)
            for c, mu, nu, rho, sg in two:
                self.add_multi_coupling(complex(c), [("Cd", mu[0], mu[1]), ("Cd", nu[0], nu[1]),
                                                     ("C", rho[0], rho[1]), ("C", sg[0], sg[1])])

    return Proxy(dict())


def numpy_H(F, L, one, two):
    """Independent explicit Jordan-Wigner Hamiltonian (scipy.sparse), same term conventions as tenpy_model."""
    import scipy.sparse as sp
    Mx = F * L
    cop = sp.csr_matrix(np.array([[0, 1], [0, 0]], float))
    Z = sp.csr_matrix(np.diag([1.0, -1.0]))
    I2 = sp.identity(2, format="csr")
    cs = []
    for j in range(Mx):
        op = sp.csr_matrix(np.array([[1.0]]))
        for i in range(Mx):
            op = sp.kron(op, Z if i < j else (cop if i == j else I2), format="csr")
        cs.append(op.astype(complex))
    cd = [c.T.tocsr() for c in cs]
    s = lambda x, l: x * F + l
    H = sp.csr_matrix((2 ** Mx, 2 ** Mx), dtype=complex)
    for c, l1, l2, d in one:
        for y in range(L):
            if 0 <= y + d < L:
                H = H + c * (cd[s(y, l1)] @ cs[s(y + d, l2)])
    for c, mu, nu, rho, sg in two:
        for x in range(L):
            if max(mu[0], nu[0], rho[0], sg[0]) + x < L:
                H = H + c * (cd[s(x + mu[0], mu[1])] @ cd[s(x + nu[0], nu[1])] @ cs[s(x + rho[0], rho[1])]
                             @ cs[s(x + sg[0], sg[1])])
    return H.toarray()


# ----------------------------------------------------------------------------------------------- free reference
def free_legs(P, L):
    """Open-chain free ground state of each leg (band only): particle numbers and cut entropies S(x), x = 1..L-1."""
    Nl, Sx = [], np.zeros(L - 1)
    for l in range(P["F"]):
        h = np.zeros((L, L), complex)
        for c, l1, l2, d in P["one_band"]:
            if l1 == l:
                for y in range(L):
                    if 0 <= y + d < L:
                        h[y, y + d] += c
        E, V = np.linalg.eigh(h)
        occ = V[:, E < 0]
        Nl.append(int(occ.shape[1]))
        Cm = occ.conj() @ occ.T  # <f+_i f_j> = sum conj(V_i) V_j
        for x in range(1, L):
            nu = np.clip(np.linalg.eigvalsh(Cm[:x, :x]).real, 1e-15, 1 - 1e-15)
            Sx[x - 1] += float(-np.sum(nu * np.log(nu) + (1 - nu) * np.log(1 - nu)))
    return Nl, Sx


def dc_fit(D, L, windows=(0.1, 0.2, 0.3)):
    x = np.arange(1, L)
    X = np.log((2 * L / np.pi) * np.sin(np.pi * x / L))
    vals = []
    for w in windows:
        m = (x >= w * L) & (x <= (1 - w) * L)
        A = np.c_[X[m] / 6, np.ones(m.sum())]
        coef = np.linalg.lstsq(A, D[m], rcond=None)[0]
        vals.append(float(coef[0]))
    return float(np.mean(vals)), float((max(vals) - min(vals)) / 2), vals


def c_open_battery(S, L):
    try:
        import cfit
        r = cfit.c_open(np.asarray(S), L, np.arange(1, L))
        return dict(value=float(r.value), stat=float(r.stat), sys=float(r.sys))
    except Exception as e:  # noqa
        return dict(error=repr(e))


# ----------------------------------------------------------------------------------------------- DMRG ladder
def dmrg_ladder(P, L, lams, chis, out, hf_mode="sub", max_sweeps=30, tag=None, budget_h=None, ckpt=None):
    from tenpy.networks.mps import MPS
    from tenpy.algorithms import dmrg
    import logging
    logging.disable(logging.WARNING)
    F = P["F"]
    Nl, S0 = free_legs(P, L)
    c_free = dc_fit(S0, L)  # slope of the exact free entropy itself (bias of the fit at this L)
    start = time.time()
    fs = P["fs"]
    G1 = np.where(fs.mis < fs.Lambda, P["G_all"], 0) / P["info"]["checks"]["C_masked"]
    # chi is the outer loop: every lam is done at the smallest chi first, so a time-out still leaves a full lam
    # ladder at the largest completed chi.  Each lam keeps its own MPS (warm start in chi, cold start in lam).
    models, states, oneloops, ts = {}, {}, {}, {}
    # checkpoint/resume: after every stage the MPS of every lam, the finished (lam, chi) stages and their records
    # are pickled to ckpt (outside results/).  A resubmitted job replays finished records and warm-starts the rest.
    done, recs = set(), []
    if ckpt:
        import pickle
        ckpt = os.path.expanduser(ckpt)
        os.makedirs(os.path.dirname(ckpt) or ".", exist_ok=True)
        if os.path.exists(ckpt):
            with open(ckpt, "rb") as fh:
                ck = pickle.load(fh)
            states_ck, done, recs = ck["states"], set(map(tuple, ck["done"])), ck["recs"]
            with open(out, "a") as fh:
                for r in recs:
                    fh.write(json.dumps(r) + "\n")
            print(json.dumps(dict(resumed=sorted(done), from_ckpt=ckpt)), flush=True)
        else:
            states_ck = {}
    else:
        states_ck = {}
    for ichi, chi in enumerate(chis):
        for lam in lams:
            if (lam, chi) in done:
                if lam not in models:  # rebuild deterministic pieces; keep the checkpointed MPS
                    t, one, two = scaled_terms(P, lam, hf_mode)
                    ts[lam] = t
                    models[lam] = tenpy_model(F, L, one, two)
                    oneloops[lam] = next((r.get("oneloop", {}) for r in recs if r.get("lam") == lam), {})
                    states[lam] = states_ck[lam]
                continue
            if budget_h and (time.time() - start) / 3600 > budget_h:
                print(json.dumps(dict(skipped_lam=lam, chi=chi, reason="budget")), flush=True)
                continue
            if lam not in models:
                t, one, two = scaled_terms(P, lam, hf_mode)
                ts[lam] = t
                models[lam] = tenpy_model(F, L, one, two)
                # one-loop comparator: strong before l_last+1 (infinite system) / before ln(Lambda L) (this size)?
                oneloops[lam] = {}
                if lam > 0:
                    for nm, lmax in (("infinite", P["info"]["l_last_switch"] + 1.0),
                                     ("size_L", float(np.log(fs.Lambda * L)))):
                        r = fs.flow(lam * G1, max(lmax, 0.0), threshold=1.0)
                        oneloops[lam][nm] = dict(lmax=lmax, reason=r["reason"], l_end=float(r["l_end"]))
                st = []
                for l in range(F):
                    occ = set(np.round(np.linspace(0, L - 1, Nl[l])).astype(int)) if Nl[l] else set()
                    assert len(occ) == Nl[l]
                    st.append(occ)
                prod = ["full" if x in st[l] else "empty" for x in range(L) for l in range(F)]
                if lam in states_ck:
                    states[lam] = states_ck[lam]
                    first = False
                else:
                    states[lam] = MPS.from_product_state(models[lam].lat.mps_sites(), prod, bc="finite", dtype=complex)
                    first = True
            else:
                first = False
            Mod, psi, t = models[lam], states[lam], ts[lam]
            t0 = time.time()
            pars = dict(trunc_params=dict(chi_max=chi, svd_min=1e-12), max_E_err=1e-9, max_S_err=1e-5,
                        min_sweeps=10 if first else 6, max_sweeps=max_sweeps, mixer=True,
                        mixer_params=dict(amplitude=1e-3 if first else 1e-5, decay=2.0, disable_after=10 if first else 4))
            eng = dmrg.TwoSiteDMRGEngine(psi, Mod, pars)
            E, psi = eng.run()
            states[lam] = psi
            Sb = np.asarray(psi.entanglement_entropy())
            Scell = np.array([Sb[x * F - 1] for x in range(1, L)])
            dens = np.real(psi.expectation_value("N")).reshape(L, F)
            D = Scell - S0
            dc = dc_fit(D, L)
            try:
                trunc = float(np.max(eng.sweep_stats["max_trunc_err"][-1:]))
                nsw = int(len(eng.sweep_stats["max_trunc_err"]))
            except Exception:  # noqa
                trunc, nsw = None, None
            rec = dict(tag=tag, member=P["info"]["member"], F=F, L=L, lam=lam, t=t, hf=hf_mode, chi=chi,
                       chi_reached=int(max(psi.chi)), E=float(np.real(E)), trunc_err=trunc, sweeps=nsw,
                       mpo_chi_max=int(max(Mod.H_MPO.chi)), S_mid=float(Scell[L // 2 - 1]),
                       S_free_mid=float(S0[L // 2 - 1]), dS_mid=float(D[L // 2 - 1]),
                       dc=dc[0], dc_spread=dc[1], dc_windows=dc[2], c_est=F + dc[0], c_free_fit=c_free[0],
                       c_open_cfit=c_open_battery(Scell, L), leg_density=dens.mean(0).tolist(),
                       N_total=float(dens.sum()), N_free=Nl, oneloop=oneloops[lam], time_s=time.time() - t0,
                       elapsed_h=(time.time() - start) / 3600, S_cells=Scell.tolist())
            print(json.dumps({k_: v_ for k_, v_ in rec.items() if k_ not in ("S_cells", "dc_windows")}), flush=True)
            with open(out, "a") as fh:
                fh.write(json.dumps(rec) + "\n")
            if ckpt:
                done.add((lam, chi)); recs.append(rec)
                with open(ckpt + ".tmp", "wb") as fh:
                    pickle.dump(dict(states=states, done=sorted(done), recs=recs), fh)
                os.replace(ckpt + ".tmp", ckpt)


# ----------------------------------------------------------------------------------------------- smoke checks
MEMBERS = {"n2e4": ("fermi_chiral_n2_e4_bpi_3.json", "model_chiralrail_n2.json"),
           "n2e6": ("fermi_chiral_n2_e6_bpi_3.json", "model_chiralrail_n2.json"),
           "n3e9": ("fermi_chiral_n3_e9_bpi_3.json", "model_chiralrail_n3.json"),
           "n3e10": ("fermi_chiral_n3_e10_bpi_3.json", "model_chiralrail_n3.json")}
KNOWN_C = {"n2e4": 11618181.535847275, "n2e6": 7326027.583340897, "n3e9": 4781047803597.056,
           "n3e10": 4357452497764.0767}  # nscaling/data/rg_chiral_*_chiralrail_n*.json, results[0].C
KNOWN_LAMC = {"n2e4": 0.6790496821919354}


def check(out, L_dmrg=24, chis=(32, 64), termwise=False, skip_dmrg=False):
    res = dict(members={})
    for key, (ff, mf) in MEMBERS.items():
        t0 = time.time()
        P = build(NS / ff, NS / mf)
        inf = P["info"]
        inf["C_known"] = KNOWN_C[key]
        inf["C_rel_err"] = abs(inf["checks"]["C_masked"] - KNOWN_C[key]) / KNOWN_C[key]
        if key in KNOWN_LAMC:
            fs = P["fs"]
            G1 = np.where(fs.mis < fs.Lambda, P["G_all"], 0) / inf["checks"]["C_masked"]
            lc = fs.critical_scale(G1, inf["l_last_switch"] + 1.0, 1.0, lo=1e-4, hi=10.0, iters=16)
            inf["lam_c"] = float(lc)
            inf["lam_c_known"] = KNOWN_LAMC[key]
        # MPO vs explicit Jordan-Wigner ED on 3 cells (lam = 0; lam = 0.3 with and without the HF counterterm)
        F = P["F"]
        from tenpy.algorithms.exact_diag import ExactDiag
        inf["ed_check"] = []
        for lam_, hfm in ((0.0, "sub"), (0.3, "sub"), (0.3, "raw")):
            t, one, two = scaled_terms(P, lam_, hfm)
            Mod = tenpy_model(F, 3, one, two)
            ed = ExactDiag(Mod)
            ed.build_full_H_from_mpo()
            ed.full_diagonalization()
            e1 = np.sort(np.real(ed.E))
            H = numpy_H(F, 3, one, two)
            herm = float(np.abs(H - H.conj().T).max())
            e2 = np.sort(np.linalg.eigvalsh(0.5 * (H + H.conj().T)))
            inf["ed_check"].append(dict(lam=lam_, hf=hfm, cells=3, sites=3 * F, max_abs_diff=float(np.abs(e1 - e2).max()),
                                        spectral_scale=float(np.abs(e2).max()), numpy_H_hermiticity=herm,
                                        mpo_chi_max=int(max(Mod.H_MPO.chi)), t=t,
                                        max_abs_two_scaled=float(max([abs(x[0]) for x in two], default=0.0)),
                                        max_abs_one_scaled=float(max(abs(x[0]) for x in one)),
                                        n_one=len(one), n_two=len(two)))
        if key == "n3e9" and termwise:
            # term-by-term MPO vs ED (diagnostic for the residual mismatch at F = 3)
            t, one, two = scaled_terms(P, 0.3, "raw")
            bad = []
            seen = set()
            for term in two:
                c0, mu, nu, rho, sg = term
                if (mu, nu, rho, sg) in seen:
                    continue
                pair = [term]
                seen.add((mu, nu, rho, sg))
                if (rho, sg) != (mu, nu):
                    pair.append((np.conj(c0), rho, sg, mu, nu))
                    seen.add((rho, sg, mu, nu))
                Mod = tenpy_model(F, 3, [], pair)
                ed = ExactDiag(Mod)
                ed.build_full_H_from_mpo()
                ed.full_diagonalization()
                e1 = np.sort(np.real(ed.E))
                H = numpy_H(F, 3, [], pair)
                e2 = np.sort(np.linalg.eigvalsh(0.5 * (H + H.conj().T)))
                dlt = float(np.abs(e1 - e2).max())
                if dlt > 1e-12 * max(1.0, abs(term[0])):
                    bad.append(dict(coef=[term[0].real, term[0].imag], modes=[list(m_) for m_ in term[1:]], diff=dlt))
            inf["termwise_bad"] = bad
            print("termwise bad", len(bad), json.dumps(bad[:20]), flush=True)
        inf["build_s"] = time.time() - t0
        res["members"][key] = inf
        print(key, json.dumps({k_: inf[k_] for k_ in ("C_rel_err", "checks", "ed_check")}), flush=True)
        if key == "n2e4":
            Pn2 = P
        if key == "n3e9":
            Pn3 = P
    if skip_dmrg:
        json.dump(res, open(out, "w"), indent=1, default=float)
        return
    # free and weakly interacting DMRG on a short chain: lam = 0 must reproduce the exact free entropies
    res["dmrg_smoke"] = []
    for PP, Ld, lams_, chis_ in ((Pn2, L_dmrg, [0.0, 0.3], list(chis)), (Pn3, 16, [0.0, 0.03], [64])):
        tmp = str(out) + ".dmrg.jsonl"
        if os.path.exists(tmp):
            os.remove(tmp)
        t0 = time.time()
        dmrg_ladder(PP, Ld, lams_, chis_, tmp, tag="smoke")
        rows = [json.loads(s_) for s_ in open(tmp)]
        Nl, S0 = free_legs(PP, Ld)
        for r in rows:
            r["max_abs_S_minus_free"] = float(np.abs(np.array(r["S_cells"]) - S0).max())
            r.pop("S_cells")
        res["dmrg_smoke"].append(dict(member=PP["info"]["member"], L=Ld, rows=rows, wall_s=time.time() - t0))
    json.dump(res, open(out, "w"), indent=1, default=float)
    print("wrote", out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("check")
    a.add_argument("--out", required=True)
    a.add_argument("--L", type=int, default=24)
    a.add_argument("--termwise", action="store_true")
    a.add_argument("--skip-dmrg", action="store_true")
    b = sub.add_parser("run")
    b.add_argument("member", choices=sorted(MEMBERS))
    b.add_argument("--L", type=int, required=True)
    b.add_argument("--lams", required=True)
    b.add_argument("--chis", required=True)
    b.add_argument("--hf", default="sub", choices=["sub", "raw"])
    b.add_argument("--max-sweeps", type=int, default=30)
    b.add_argument("--budget-h", type=float, default=None)
    b.add_argument("--out", required=True)
    b.add_argument("--ckpt", default=None, help="pickle path for MPS checkpoint/resume (keep outside results/)")
    A = ap.parse_args()
    np.set_printoptions(precision=6)
    if A.cmd == "check":
        check(A.out, A.L, termwise=A.termwise, skip_dmrg=A.skip_dmrg)
    else:
        ff, mf = MEMBERS[A.member]
        P = build(NS / ff, NS / mf)
        meta = dict(meta=P["info"], args=vars(A))
        with open(A.out, "a") as fh:
            fh.write(json.dumps(meta, default=float) + "\n")
        print(json.dumps(meta, default=float), flush=True)
        dmrg_ladder(P, A.L, [float(x) for x in A.lams.split(",")], [int(x) for x in A.chis.split(",")], A.out,
                    hf_mode=A.hf, max_sweeps=A.max_sweeps, tag=A.member, budget_h=A.budget_h,
                    ckpt=A.ckpt)
