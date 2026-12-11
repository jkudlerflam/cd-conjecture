"""[numerical] Self-consistent Hartree-Fock at mu=0 (grand canonical), started from the free sea,
for a scan of t. Records filling, number of Fermi points, HF energy per cell. Writes hf_scan.json."""
import json, time
import numpy as np
import model as M
from rg_hf import fermi_points

NK = 4000
ks = 2 * np.pi * (np.arange(NK) + 0.5) / NK


def hf_energy(tt, G):
    """<H>/L per cell in band units for the Slater state with correlation G (scalar dropped)."""
    hs = M.h_free(ks) + tt ** 2 * M.h4_onebody_symbol(ks)
    e = 0
    # one-body: sum_k tr(h(k) P(k)^T) ; P_ji = <c^dag_i c_j>; use G(d) via Fourier: simpler use mean-field symbol
    hf = tt ** 2 * M.hf_symbol(ks, G)
    # E = sum <h> + 1/2 <hf>
    return hs, hf


def run(tt, start=None, mix=0.3, maxit=600):
    G, _ = M.make_G(M.h_free, nk=NK) if start is None else (start, None)
    for it in range(maxit):
        hs = lambda k, G=G: M.h_free(k) + tt ** 2 * (M.h4_onebody_symbol(k) + M.hf_symbol(k, G))
        Gn, fill = M.make_G(hs, nk=NK)
        diff = max(np.abs(Gn(d) - G(d)).max() for d in (-1, 0, 1))
        G = lambda d, Gn=Gn, Go=G: (1 - mix) * Go(d) + mix * Gn(d)
        if diff < 1e-10:
            break
    # energy per cell: E = sum_k tr[(h0+h1) P] + 1/2 sum_k tr[Sigma_2body P]
    e, v = np.linalg.eigh(hs(ks))
    occ = (e < 0)
    P = np.einsum('kin,kn,kjn->kij', v, occ, v.conj())  # P_ij = <c^dag_j c_i>
    h01 = M.h_free(ks) + tt ** 2 * M.h4_onebody_symbol(ks)
    sig = tt ** 2 * M.hf_symbol(ks, Gn)
    E = np.real(np.einsum('kij,kji->', h01 + 0.5 * sig, P)) / NK
    fp = fermi_points(hs, ngrid=200001)
    return dict(t=tt, iters=it + 1, converged=bool(diff < 1e-10), filling=float(fill),
                n_fermi_points=len(fp), k=[p['k'] for p in fp], v=[p['v'] for p in fp],
                E_HF_per_cell=float(E)), Gn


if __name__ == "__main__":
    t0 = time.time()
    out = []
    for tt in [3e-5, 1e-4, 1.25e-4, 1.5e-4, 1.75e-4, 2e-4, 2.5e-4, 3e-4, 1e-3, 3e-3]:
        r, _ = run(tt)
        out.append(r)
        print(r['t'], r['iters'], r['converged'], r['filling'], r['n_fermi_points'], r['E_HF_per_cell'], flush=True)
    json.dump(dict(status="[numerical] self-consistent HF, NK=%d, mu=0, damped iteration from free sea" % NK,
                   scan=out, runtime_s=time.time() - t0), open(M.HERE / "hf_scan.json", "w"), indent=1)
