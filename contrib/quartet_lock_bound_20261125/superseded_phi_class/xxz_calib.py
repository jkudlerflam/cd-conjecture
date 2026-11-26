"""Sine-Gordon calibration in the right class: XXZ chain with Delta = cos(gamma) and a staggered field,
H = sum_j (Sx Sx + Sy Sy + Delta Sz Sz) + (h/2) sum_j (-1)^j Z_j  (S = sigma/2).
Luttinger K = pi/(2(pi-gamma)); the staggered field cos(2 phi) has dimension K, so Delta = -0.338 gives x = 1.281.
Spin velocity v = (pi/2) sin(gamma)/gamma.  Soliton mass M (inverse sites) from the bulk decay of <S^- S^+>.
usage: python xxz_calib.py run L h chi_max out.json   |   python xxz_calib.py corr L h chi_max out.json"""
import os, sys, json, time, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
import z2dmrg as Z   # codex/work_C195/z2dmrg.py plus a gesvd fallback when gesdd fails
DELTA = -0.338
def _rc(psi):
    """right_canonicalize with the norm divided out at every step (a 512-site random start overflows otherwise)."""
    for j in range(psi.L - 1, 0, -1):
        Z._rq_move_left(psi, j)
        psi.M[j - 1] /= np.linalg.norm(psi.M[j - 1])
    psi.M[0] /= np.linalg.norm(psi.M[0])
Z.right_canonicalize = _rc
def mpo(L, h):
    X = np.array([[0, 1], [1, 0]], dtype=complex); Y = np.array([[0, -1j], [1j, 0]]); ZZ = np.diag([1.0, -1.0])
    h2 = 0.25 * (np.kron(X, X) + np.kron(Y, Y) + DELTA * np.kron(ZZ, ZZ))
    h1 = [0.5 * h * (-1) ** j * ZZ for j in range(L)]
    return Z.MPO(L, [h2.real.astype(complex)] * (L - 1), h1)
def ground(L, h, chi_max, P=0, log=None):
    H = mpo(L, h)
    import os
    psi = Z.random_mps(L, P, D0=16, seed=int(os.environ.get("SEED", "1")))
    sw = []
    for chi, a in ((32, 1e-3), (64, 1e-4), (96, 0.0), (128, 0.0)):
        if chi <= chi_max: sw += [dict(chi=chi, alpha=a, res_tol=1e-7, maxit=200)] * 2
    c = 160
    while c <= chi_max:
        sw += [dict(chi=c, alpha=0.0, res_tol=1e-8, maxit=300)] * 2; c = int(c * 1.5)
    sw += [dict(chi=chi_max, alpha=0.0, res_tol=1e-9, maxit=300)] * 2
    psi, hist = Z.dmrg(psi, H, sw, log=log)
    return psi, hist, H
def corr(psi, i0, rmax):
    E = np.ones((1, 1), dtype=complex)
    for j in range(i0): E = Z._apply_site(E, psi.M[j], None)
    E = Z._apply_site(E, psi.M[i0], Z.SM)
    out = []
    for j in range(i0 + 1, min(psi.L, i0 + rmax + 1)):
        out.append(complex(np.trace(Z._apply_site(E, psi.M[j], Z.SP))))
        E = Z._apply_site(E, psi.M[j], None)
    return np.array(out)
if __name__ == '__main__':
    mode, L, h, chi, fout = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    t0 = time.time()
    psi, hist, H = ground(L, h, chi)
    S = Z.entropies(psi)
    res = dict(L=L, h=h, chi=chi, Delta=DELTA, E=Z.energy(psi, H), S=S.tolist(), Sbar6=Z.sbar(S, L, 6),
               trunc=[x.get('trunc') for x in hist], Sbar6_hist=[x.get('Sbar6') for x in hist], t=time.time() - t0)
    if mode == 'corr':
        i0 = L // 4
        g = corr(psi, i0, L // 2)
        res['corr_i0'] = i0; res['corr'] = [[x.real, x.imag] for x in g]
    json.dump(res, open(fout, 'w'))
    print(f'L={L} h={h} chi={chi} Sbar6={res["Sbar6"]:.6f} E={res["E"]:.10f} t={res["t"]:.0f}s', flush=True)
