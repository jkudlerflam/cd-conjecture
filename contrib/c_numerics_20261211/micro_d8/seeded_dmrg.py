"""DMRG on the literal bond seeded with the free logical Fermi sea of the leading band.
Plain DMRG from a product code state stays frozen in that product state (the inter-cell
hopping is a 4th-order, multi-site process of size ~1e-10).  Here we (1) find the ground
state of the free logical chain H = sum_j c_j^dag T c_{j+1} + h.c. (n orbitals per cell, Jordan-
Wigner order = physical order; signs of T checked against the 2-cell ED effective block),
(2) embed it in the physical code sector (walls P, endpoint zeros), (3) run DMRG on the
literal bond from it, and compare the final energy with the product-seeded run.
Usage: python3 seeded_dmrg.py '<json>' out.json"""
import sys, json, time, warnings
import numpy as np
warnings.filterwarnings("ignore")
from tenpy.networks.site import FermionSite
from tenpy.networks.mps import MPS
from tenpy.models.lattice import TrivialLattice
from tenpy.models.model import CouplingModel, MPOModel
from tenpy.algorithms import dmrg
from micro_model import MicroD8
from band import transfer

class Logical(CouplingModel, MPOModel):
    def __init__(self, T, N):
        n = T.shape[0]
        sites = [FermionSite(conserve="N") for _ in range(n*N)]
        lat = TrivialLattice(sites, bc_MPS="finite", bc="open")
        CouplingModel.__init__(self, lat)
        for j in range(N-1):
            for i in range(n):
                for k in range(n):
                    if T[i, k] != 0:
                        self.add_coupling_term(T[i, k], j*n+i, (j+1)*n+k, "Cd", "C", plus_hc=True)
        MPOModel.__init__(self, lat, self.calc_H_MPO())

def opts(chi, sweeps):
    return dict(mixer=True, max_E_err=1e-15, max_S_err=1e-7, min_sweeps=3, max_sweeps=sweeps,
                trunc_params=dict(chi_max=chi, svd_min=1e-14), max_N_sites_per_ring=100000,
                lanczos_params=dict(N_max=40, E_tol=1e-16, P_tol=1e-14), combine=True)

def main(p, out):
    n, N = p["n"], p["N"]; nf = p.get("nf", n*N//2)
    T = transfer(n, p["D"], p["a"], p["w"], p.get("termination", 0.0))
    LM = Logical(T/np.abs(T).max(), N)
    init = []
    for j in range(n*N):
        init.append("full" if j in set(np.round((np.arange(nf)+0.5)*n*N/nf-0.5).astype(int)) else "empty")
    psiL = MPS.from_product_state(LM.lat.mps_sites(), init, bc="finite")
    E_L, psiL = dmrg.TwoSiteDMRGEngine(psiL, LM, opts(p.get("chiL", 256), 20)).run()
    SL = psiL.entanglement_entropy()
    M = MicroD8(p)
    sites = M.lat.mps_sites()
    Bflat = []; li = 0
    fs = LM.lat.mps_sites()[0]
    for s, k in zip(sites, M.kinds):
        chi_now = psiL.get_B(li, "B").to_ndarray().shape[0] if li < n*N else 1
        if k == "W":
            B = np.zeros((chi_now, 2, chi_now)); B[:, s.state_index("P"), :] = np.eye(chi_now)
            Bflat.append(B); continue
        # bulk: endpoint zeros or a logical bit
        pos = None
        cellpos = len([1 for x in M.kinds[:len(Bflat)] if True])
        Bflat.append(None)
    # fill bulk tensors in order
    out_list = []; li = 0
    idx_bulk = 0
    for idx, (s, k) in enumerate(zip(sites, M.kinds)):
        if k == "W":
            out_list.append(Bflat[idx]); continue
        r = (idx % (n+3))  # 1..n+2 inside the cell
        if r == 1 or r == n+2:
            chi_now = psiL.get_B(li, "B").to_ndarray().shape[0] if li < n*N else psiL.get_B(n*N-1, "B").to_ndarray().shape[2]
            B = np.zeros((chi_now, 6, chi_now)); B[:, s.state_index("0"), :] = np.eye(chi_now)
        else:
            BL = psiL.get_B(li, "B").to_ndarray()   # vL, p, vR ; p: empty, full
            B = np.zeros((BL.shape[0], 6, BL.shape[2]))
            B[:, s.state_index("0"), :] = BL[:, fs.state_index("empty"), :]
            B[:, s.state_index("1"), :] = BL[:, fs.state_index("full"), :]
            li += 1
        out_list.append(B)
    # fix wall tensors' bond dims (walls inherit neighbouring bond dimension)
    for idx, k in enumerate(M.kinds):
        if k == "W":
            chi_left = out_list[idx-1].shape[2] if idx > 0 else 1
            B = np.zeros((chi_left, 2, chi_left)); B[:, sites[idx].state_index("P"), :] = np.eye(chi_left)
            out_list[idx] = B
    psi = MPS.from_Bflat(sites, [b.transpose(1, 0, 2) for b in out_list], bc="finite", permute=False, form=None)
    psi.canonical_form()
    S0 = psi.entanglement_entropy()
    E0 = M.H_MPO.expectation_value(psi)
    res = dict(p=p, E_logical=E_L, S_logical=SL.tolist(), E_seed=float(E0), S_seed=S0.tolist(), runs=[])
    for chi in p.get("chis", [128]):
        t0 = time.time()
        eng = dmrg.TwoSiteDMRGEngine(psi, M, opts(chi, p.get("sweeps", 10)))
        E, psi = eng.run()
        S = psi.entanglement_entropy()
        n1 = psi.expectation_value("K_1_1", sites=[i for i, k in enumerate(M.kinds) if k == "B"]).tolist()
        res["runs"].append(dict(chi=chi, E=E, S=S.tolist(), n1=n1, seconds=time.time()-t0,
                                maxchi=int(max(psi.chi))))
        print("seeded chi=%d E=%.15f Smax=%.4f (seed E=%.15f Smax=%.4f) t=%.0f" % (chi, E, S.max(), E0, S0.max(), time.time()-t0), flush=True)
        json.dump(res, open(out, "w"), indent=1)

if __name__ == "__main__":
    main(json.loads(sys.argv[1]), sys.argv[2])
