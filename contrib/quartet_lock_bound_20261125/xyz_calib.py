"""Theta-class calibration: the exact analogue of the pair P and quartet O4 = P^2.
Open XXZ chain at Delta = cos(gamma), K = pi/(2(pi - gamma)) = 0.78 (Delta = 0.4285), plus the XY anisotropy
  H = sum_j [(1+g) Sx Sx + (1-g) Sy Sy + Delta Sz Sz]  =  XXZ + (g/2) sum (S+S+ + S-S-).
S+ ~ (-1)^j e^{i theta} has dimension 1/(4K) = 0.32 (transverse exponent 1/(2K) = 0.641 = the measured eta_pair),
and the anisotropy is cos(2 theta) of dimension 1/K = 1.282 = the measured x4.  The open ends leave theta free.
Detuned version (environment QDET = q): the anisotropy becomes (g/2) sum_j [e^{-iq(j+1/2)} s+ s+ + h.c.] ~ cos(2 theta - q x),
the quartet with momentum mismatch q.  Parity sector from PAR (0 or 1), random-start seed from SEED.
Modes:  gap  L g chi out   (energy and entropies only; run in both parities, the splitting gives the soliton mass)
        mass L g chi out   (connected staggered <Sz Sz> from i0 = L/4; fails for small g, the finite chain is a cat state)
        run  L g chi out   (entropies, transverse rows <S- S+> from i0 = L/2-3..L/2, as C193b's pair rows)
        anom L g chi out   (anomalous rows <S+ S+> and normal rows <S- S+> from i0 = L/2 - s - a, s = 4..64, a = 0..3,
                            the rows of contrib/vdelta8_rerun_20261125's anom4.py; anom_ratio.py turns them into R4)
Example: QDET=0.0186 python xyz_calib.py run 256 0.0072 160 xyz_out/xd256_0.0072_q0.0186.json   (about 1 h, one core)"""
import os, sys, json, time, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lib'))
import z2dmrg as Z   # codex/work_C195/z2dmrg.py plus a gesvd fallback when gesdd fails
DELTA = 0.4285
def _rc(psi):
    for j in range(psi.L - 1, 0, -1):
        Z._rq_move_left(psi, j)
        psi.M[j - 1] /= np.linalg.norm(psi.M[j - 1])
    psi.M[0] /= np.linalg.norm(psi.M[0])
Z.right_canonicalize = _rc
def mpo(L, g):
    X = np.array([[0, 1], [1, 0]], dtype=complex); Y = np.array([[0, -1j], [1j, 0]]); ZZ = np.diag([1.0, -1.0])
    q = float(os.environ.get('QDET', '0'))
    if q == 0.0:
        h2 = 0.25 * ((1 + g) * np.kron(X, X) + (1 - g) * np.kron(Y, Y) + DELTA * np.kron(ZZ, ZZ))
        return Z.MPO(L, [h2.real.astype(complex)] * (L - 1), [np.zeros((2, 2), dtype=complex)] * L)
    # detuned anisotropy (g/2) sum_j [e^{-iq(j+1/2)} s+ s+ + h.c.] ~ cos(2 theta - q x): the momentum-q quartet
    sp = np.array([[0, 1], [0, 0]], dtype=complex)          # sigma+ in the basis (up, down)
    h0 = 0.25 * (np.kron(X, X) + np.kron(Y, Y) + DELTA * np.kron(ZZ, ZZ))
    pp = np.kron(sp, sp)
    h2s = [h0 + 0.5 * g * (np.exp(-1j * q * (j + 0.5)) * pp + np.exp(1j * q * (j + 0.5)) * pp.conj().T) for j in range(L - 1)]
    return Z.MPO(L, h2s, [np.zeros((2, 2), dtype=complex)] * L)
def ground(L, g, chi_max, P=0):
    H = mpo(L, g)
    psi = Z.random_mps(L, P, D0=16, seed=int(os.environ.get('SEED', '1')), dtype=(complex if float(os.environ.get('QDET', '0')) else float))
    sw = []
    for chi, a in ((32, 1e-3), (64, 1e-4), (96, 0.0), (128, 0.0)):
        if chi <= chi_max: sw += [dict(chi=chi, alpha=a, res_tol=1e-7, maxit=200)] * 2
    c = 160
    while c <= chi_max:
        sw += [dict(chi=c, alpha=0.0, res_tol=1e-8, maxit=300)] * 2; c = int(c * 1.5)
    sw += [dict(chi=chi_max, alpha=0.0, res_tol=1e-9, maxit=300)] * 2
    psi, hist = Z.dmrg(psi, H, sw)
    return psi, hist, H
def env_to(psi, i0):
    E = np.ones((1, 1), dtype=complex)
    for j in range(i0): E = Z._apply_site(E, psi.M[j], None)
    return E
def row(psi, i0, A, B, jmax):
    E = Z._apply_site(env_to(psi, i0), psi.M[i0], A); out = []
    for j in range(i0 + 1, jmax + 1):
        out.append(complex(np.trace(Z._apply_site(E, psi.M[j], B)))); E = Z._apply_site(E, psi.M[j], None)
    return out
def onepoint(psi, O):
    E = np.ones((1, 1), dtype=complex); out = []
    for j in range(psi.L):
        out.append(complex(np.trace(Z._apply_site(E, psi.M[j], O)))); E = Z._apply_site(E, psi.M[j], None)
    return np.array(out)
if __name__ == '__main__':
    mode, L, g, chi, fout = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    t0 = time.time()
    P = int(os.environ.get('PAR', '0'))
    psi, hist, H = ground(L, g, chi, P=P)
    S = Z.entropies(psi)
    res = dict(L=L, g=g, chi=chi, P=P, Delta=DELTA, q=float(os.environ.get('QDET', '0')), E=Z.energy(psi, H), S=S.tolist(), Sbar6=Z.sbar(S, L, 6),
               trunc=[x.get('trunc') for x in hist], Sbar6_hist=[x.get('Sbar6') for x in hist])
    zj = onepoint(psi, Z.ZZ_).real
    if mode == 'gap':
        pass
    elif mode == 'mass':
        i0 = L // 4
        zz = np.array(row(psi, i0, Z.ZZ_, Z.ZZ_, i0 + L // 2)).real - zj[i0] * zj[i0 + 1:i0 + L // 2 + 1]
        res['zz_i0'] = i0; res['zz'] = zz.tolist()
    elif mode == 'anom':
        # anomalous / normal transverse rows: <S+_i0 S+_j> (first order in g) and <S-_i0 S+_j>
        res['anom'] = {}
        for i0 in sorted({L // 2 - sh - a for sh in (4, 8, 16, 32, 64) for a in range(4) if L // 2 - sh - a >= L // 8}):
            pp = row(psi, i0, Z.SP, Z.SP, L - 1); mp = row(psi, i0, Z.SM, Z.SP, L - 1)
            res['anom'][str(i0)] = dict(pp=[[v.real, v.imag] for v in pp], mp=[[v.real, v.imag] for v in mp])
    else:
        res['Dt'] = {str(i0): [[v.real, v.imag] for v in row(psi, i0, Z.SM, Z.SP, L - 1)] for i0 in range(L // 2 - 3, L // 2 + 1)}
    res['t'] = time.time() - t0
    json.dump(res, open(fout, 'w'))
    print(f'{mode} L={L} g={g} chi={chi} Sbar6={res["Sbar6"]:.6f} t={res["t"]:.0f}s', flush=True)
