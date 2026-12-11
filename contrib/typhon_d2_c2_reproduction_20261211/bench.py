"""Timing of the two-site update at production bond dimensions (synthetic Hermitian environments)."""
import sys, os, time, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import z2mps as Z
mpo = Z.model({'name': 'p153c'})[0]
out = []
for chi in [int(c) for c in sys.argv[1:]] or [512, 1024, 1536]:
    rng = np.random.default_rng(0)
    hd = chi // 2
    def herm(n):
        a = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n)); return (a + a.conj().T) / 2
    Lenv = {a: {p: (herm(hd) if mpo.par[a] == 0 else rng.standard_normal((hd, hd)) + 0j) for p in (0, 1)} for a in range(5)}
    Lenv[0] = {0: 'I', 1: 'I'}
    Renv = {a: {p: (herm(hd) if mpo.par[a] == 0 else rng.standard_normal((hd, hd)) + 0j) for p in (0, 1)} for a in range(5)}
    Renv[4] = {0: 'I', 1: 'I'}
    dm = Z.DMRG.__new__(Z.DMRG); dm.mpo = mpo
    keys = [(pl, s1, s2) for pl in (0, 1) for s1 in (0, 1) for s2 in (0, 1)]
    shapes = [(hd, hd)] * 8
    offs = np.arange(9) * hd * hd
    th = {k: rng.standard_normal((hd, hd)) + 1j * rng.standard_normal((hd, hd)) for k in keys}
    dm._matvec_blocks(th, Lenv, Renv)
    t0 = time.time()
    for _ in range(3): dm._matvec_blocks(th, Lenv, Renv)
    tmv = (time.time() - t0) / 3
    t0 = time.time(); prec = dm._preconditioner(keys, shapes, offs, Lenv, Renv); tpb = time.time() - t0
    r = np.concatenate([th[k].ravel() for k in keys])
    t0 = time.time(); prec(r, 0.0); tpa = time.time() - t0
    M = rng.standard_normal((chi, chi)) + 1j * rng.standard_normal((chi, chi))
    t0 = time.time(); Z._svd(M); tsvd = 2 * (time.time() - t0)
    d = dict(chi=chi, t_matvec=tmv, t_prec_build=tpb, t_prec_apply=tpa, t_split=tsvd)
    out.append(d); print(json.dumps(d), flush=True)
