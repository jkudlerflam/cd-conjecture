"""fastmodel.py vs model.py on small rings, with J, tau, lam, kap all on."""
import numpy as np, model, fastmodel
worst = 0
for m, L, N, J, tau, lam, kap in ((4, 24, 4, 1.3, 0.3 + 0.2j, 0.7, 0.5), (3, 18, 4, 5.0, 2.0, 1.0, 1.0), (4, 20, 3, -0.8, 0, 1, 1)):
    for step in (1, m):
        fm = fastmodel.Model(L, m, N, step)
        sts = model.all_states(L, m, N)
        assert fm.nstates == len(sts)
        for kk in range(L // step):
            H1 = model.hamiltonian(model.Sector(L, m, N, step, kk, states=sts), J=J, tau=tau, lam=lam, kap=kap).toarray()
            H2, _, _ = fm.H(kk, J=J, tau=tau, lam=lam, kap=kap)
            e1 = np.linalg.eigvalsh(H1); e2 = np.linalg.eigvalsh(H2.toarray())
            worst = max(worst, abs(e1 - e2).max() if len(e1) else 0)
print('fastmodel vs model max eigenvalue difference:', worst)
