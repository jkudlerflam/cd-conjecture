"""Interacting logical models on open chains: tenpy DMRG, one spinless-fermion site per orbital, N conserved.

Models (energies in units stated per model):
  coef2  : n=2 COEFFICIENT.md member (units |T00| = lambda^2 g^2 scale). Leading symbol T, u, chi plus
           g^2 * [exact order-g^4 two-cell junction of h4_n2.json without its scalar] on every junction.
           Parameter G2 = g^2.
  band:F : single orbital per cell, reciprocal band eps(k) = W * prod_a (cos k - cos k_a)/norm with F
           Fermi pairs at the k_a of a certified member (range-F hopping), plus V n_x n_{x+1}
           (V in units of the band's max |eps| = 1).
Usage: python3 dmrg.py MODEL PARAM NCELLS CHI_MAX [kfs]
Output: data/dmrg_<model>_<param>_N<N>.json with cell-cut entropies, filling, energy, truncation error.
"""
import json, sys, time
import numpy as np
from tenpy.networks.site import FermionSite
from tenpy.models.lattice import Chain
from tenpy.models.model import CouplingMPOModel, CouplingModel, MPOModel
from tenpy.models.lattice import Lattice
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
from members import coefficient_n2

H4 = json.load(open(__import__("pathlib").Path(__file__).with_name("h4_n2.json")))


def coef2_terms(Ncell, g2):
    """Return (n_orb, hop list (a, i, j) meaning a c_i^dag c_j + h.c. for i<j or onsite i==j, dens list (V, i, j))."""
    m = coefficient_n2()
    n = 2
    T = np.array([[float(m["T"][i, j]) for j in range(n)] for i in range(n)])
    u, chi = float(m["u"]), float(m["chi"])
    one, two = [], []
    site = lambda x, i: n*x + i
    for x in range(Ncell):
        for i in range(n):
            one.append((u, site(x, i), site(x, i)))
        one.append((1j*chi, site(x, 0), site(x, 1)))  # i chi c0^dag c1 + h.c.
    for x in range(Ncell-1):
        for i in range(n):
            for j in range(n):
                one.append((T[i, j], site(x, i), site(x+1, j)))  # T_ij c^dag_{x,i} c_{x+1,j} + h.c.
        # junction terms, modes 0,1 = cell x orbitals, 2,3 = cell x+1 orbitals
        mode = [site(x, 0), site(x, 1), site(x+1, 0), site(x+1, 1)]
        for lab, val in H4["h4_terms"].items():
            ops = lab.split()
            if lab == "1":
                continue
            if len(ops) == 2:
                a, b = int(ops[0][2:]), int(ops[1][1:])
                if a == b:
                    one.append((g2*val, mode[a], mode[a]))
                elif a < b:  # symmetric pair, add once with h.c.
                    one.append((g2*val, mode[a], mode[b]))
            elif len(ops) == 4:  # cd a cd b c b c a = n_a n_b
                a, b = int(ops[0][2:]), int(ops[1][2:])
                two.append((g2*val, mode[a], mode[b]))
            else:
                raise ValueError(lab)
    return n, one, two


def band_terms(Ncell, kfs, V):
    """eps(k) = c0 * prod_a (cos k - cos k_a) expanded in cos(rk); hop t_r = coeff/2."""
    # polynomial in x = cos k
    p = np.poly1d([1.0])
    for ka in kfs:
        p = p*np.poly1d([1.0, -np.cos(ka)])
    ks = np.linspace(0, 2*np.pi, 4096, endpoint=False)
    eps = p(np.cos(ks))
    p = p/np.abs(eps).max()
    t = np.fft.ifft(p(np.cos(ks))).real
    F = len(kfs)
    one, two = [], []
    for x in range(Ncell):
        one.append((t[0], x, x))
        for r in range(1, F+1):
            if x + r < Ncell:
                one.append((t[r], x, x+r))
        if x + 1 < Ncell:
            two.append((V, x, x+1))
    return 1, one, two


def free_open(L, one):
    h = np.zeros((L, L), complex)
    for a, i, j in one:
        if i == j:
            h[i, i] += a
        else:
            h[i, j] += a; h[j, i] += np.conj(a)
    E, U = np.linalg.eigh(h)
    occ = E < 0
    C = U[:, occ] @ U[:, occ].conj().T
    return int(occ.sum()), C, E


def ent_cuts(C, n):
    L = C.shape[0]
    S = []
    for x in range(1, L//n):
        w = np.linalg.eigvalsh(C[:n*x, :n*x])
        w = w[(w > 1e-14) & (w < 1-1e-14)]
        S.append(float(-np.sum(w*np.log(w) + (1-w)*np.log(1-w))))
    return S


class Model(CouplingMPOModel):
    def init_sites(self, p):
        return FermionSite(conserve="N")

    def init_lattice(self, p):
        return Chain(p["L"], self.init_sites(p), bc="open", bc_MPS="finite")

    def init_terms(self, p):
        for a, i, j in p["one"]:
            if i == j:
                self.add_onsite_term(float(np.real(a)), i, "N")
            else:
                self.add_coupling_term(a, i, j, "Cd", "C", op_string="JW", plus_hc=True)
        for v, i, j in p["two"]:
            self.add_coupling_term(v, min(i, j), max(i, j), "N", "N")


def run(model, param, Ncell, chi, kfs=None):
    if model == "coef2":
        n, one, two = coef2_terms(Ncell, param)
    else:
        n, one, two = band_terms(Ncell, kfs, param)
    L = n*Ncell
    Nf, C, E = free_open(L, [o for o in one])
    S_free = ent_cuts(C, n)
    filling = Nf
    p = dict(L=L, one=one, two=two)
    M = Model(p)
    # initial state: spread particles evenly
    occ = np.zeros(L, int)
    occ[np.round(np.linspace(0, L-1, filling)).astype(int)] = 1
    psi = MPS.from_product_state(M.lat.mps_sites(), ["full" if o else "empty" for o in occ], bc="finite")
    params = dict(mixer=True, max_E_err=1e-13, max_S_err=1e-7, min_sweeps=8, max_sweeps=int(__import__("os").environ.get("SWEEPS", 40)),
                  chi_list={0: 32, 4: 96, 8: chi//2, 12: chi}, trunc_params=dict(chi_max=chi, svd_min=1e-12))
    t0 = time.time()
    info = dmrg.run(psi, M, params)
    Sb = psi.entanglement_entropy()
    S_cells = [float(Sb[n*x-1]) for x in range(1, Ncell)]
    return dict(model=model, param=param, Ncell=Ncell, n=n, chi=chi, kfs=kfs, filling=filling, E=float(info["E"]),
                trunc_err=float(max(info["sweep_statistics"]["max_trunc_err"][-1:] or [0])),
                max_bond=int(max(psi.chi)), S_cells=S_cells, S_free_cells=S_free, time=time.time()-t0)


def fit_c(S, N, lo=0.2, hi=0.8):
    x = np.arange(1, N)
    sel = (x >= lo*N) & (x <= hi*N)
    X = np.log(2*N/np.pi*np.sin(np.pi*x[sel]/N))
    A = np.vstack([X, np.ones(sel.sum())]).T
    coef, *_ = np.linalg.lstsq(A, np.array(S)[sel], rcond=None)
    return 6*coef[0]


if __name__ == "__main__":
    model, param, Ncell, chi = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    kfs = [float(k) for k in sys.argv[5].split(",")] if len(sys.argv) > 5 else None
    r = run(model, param, Ncell, chi, kfs)
    r["E_free_exact"] = None
    r["c_fit"], r["c_fit_free"] = fit_c(r["S_cells"], Ncell), fit_c(r["S_free_cells"], Ncell)
    tag = model if model == "coef2" else f"band{len(kfs)}"
    json.dump(r, open(f"data/dmrg_{tag}_{param:g}_N{Ncell}.json", "w"))
    print(json.dumps({k: r[k] for k in ("model", "param", "Ncell", "filling", "E", "trunc_err", "max_bond", "c_fit", "c_fit_free", "time")}))
