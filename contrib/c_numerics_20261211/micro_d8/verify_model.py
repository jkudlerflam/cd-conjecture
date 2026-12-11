"""Verify the tenpy MPO against bond.py: <phi|H|psi> on random product states, 1 and 2 cells."""
import numpy as np
from tenpy.networks.mps import MPS
from micro_model import MicroD8, reference_apply, check_restriction_exact, WALL, BULK

assert check_restriction_exact()
print("restriction to {P,Q} on walls / bulk letters on bulk sites is exact")
rng = np.random.default_rng(1)
for n, N in ((1, 1), (2, 1), (1, 2), (2, 2)):
    p = dict(n=n, N=N, w=0.3, D=2.0, a=0.75, g=0.37, lam=0.11, U=13.0, field=0.013,
             termination=0.7, wall_mu=0.4)
    M = MicroD8(p, conserve=False)
    kinds = M.kinds
    errs = []
    for trial in range(3):
        vecs = [rng.normal(size=(2 if k == "W" else 6)) + 1j*rng.normal(size=(2 if k == "W" else 6)) for k in kinds]
        vecs = [v/np.linalg.norm(v) for v in vecs]
        # tenpy sorts by charge; map label-ordered vectors to site basis order
        vt = []
        for s, v, k in zip(M.lat.mps_sites(), vecs, kinds):
            letters = WALL if k == "W" else BULK
            u = np.zeros(len(letters), complex)
            for j, x in enumerate(letters):
                u[s.state_index(x)] = v[j]
            vt.append(u)
        psi = MPS.from_product_state(M.lat.mps_sites(), vt, bc="finite", dtype=complex)
        e_mpo = M.H_MPO.expectation_value(psi)
        T = vecs[0]
        for v in vecs[1:]:
            T = np.multiply.outer(T, v)
        HT = reference_apply(p, T, kinds)
        e_ref = np.vdot(T, HT)
        errs.append(abs(e_mpo - e_ref))
    print("n=%d N=%d sites=%d  max |<H>_mpo - <H>_bond.py| = %.2e" % (n, N, len(kinds), max(errs)))
    assert max(errs) < 1e-10
