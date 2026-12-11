"""Core helpers for the SU(2)-symmetric d=4 search (spin-3/2 and spin-orbital chains).

Reuses the sibling team's momentum ED (../../d4_nn_unbounded_20261211/numerics/tools/ed.py), imported read-only.
Local basis for spin-3/2: index a = 0..3 <-> m = 3/2 - a.  U(1) charge q[a] = 3 - a (= m + 3/2), so
Sz_tot = 0 <-> Q = 3L/2 (L even).  Every SU(2) multiplet (integer spin, L even) has an Sz=0 member, so the
Sz=0 sector contains the whole spectrum up to multiplicities.
"""
import os, sys, time
for v in ('NUMBA_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(v, '2' if v == 'NUMBA_NUM_THREADS' else '1')
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.join(HERE, '..', '..', 'd4_nn_unbounded_20261211', 'numerics', 'tools')
sys.path.insert(0, TOOLS)
from ed import Sector, entropies  # noqa: E402


def spin_ops(s):
    m = np.arange(s, -s - 1, -1)
    Sz = np.diag(m).astype(complex)
    Sp = np.zeros((len(m), len(m)), complex)
    for i in range(1, len(m)):
        Sp[i - 1, i] = np.sqrt(s * (s + 1) - m[i] * (m[i] + 1))
    Sx = (Sp + Sp.T) / 2; Sy = (Sp - Sp.T) / (2j)
    return Sx, Sy, Sz


SX, SY, SZ = spin_ops(1.5)
I4 = np.eye(4)
SS = sum(np.kron(a, a) for a in (SX, SY, SZ)).real   # eigenvalues J(J+1)/2 - 15/4
CH32 = [3, 2, 1, 0]


def projectors32():
    """P_J for total bond spin J=0..3 (16x16 real)."""
    Ps = []
    for J in range(4):
        x = J * (J + 1) / 2 - 15 / 4
        P = np.eye(16)
        for K in range(4):
            if K != J:
                y = K * (K + 1) / 2 - 15 / 4
                P = P @ (SS - y * np.eye(16)) / (x - y)
        Ps.append(P)
    return Ps


PJ = projectors32()


def bond_lam(lam):
    """h = sum_J lam[J] P_J."""
    return sum(l * P for l, P in zip(lam, PJ)).astype(complex)


def bond_angles(theta, phi):
    """h = cos th cos ph (S.S) + sin th cos ph (S.S)^2 + sin ph (S.S)^3 (task parametrisation)."""
    return (np.cos(theta) * np.cos(phi) * SS + np.sin(theta) * np.cos(phi) * SS @ SS
            + np.sin(phi) * SS @ SS @ SS).astype(complex)


def lam_of_bond(h):
    return np.array([np.trace(h @ P).real / np.trace(P) for P in PJ])


SWAP = np.zeros((16, 16))
for a in range(4):
    for b in range(4):
        SWAP[b * 4 + a, a * 4 + b] = 1


def low_spectrum(h, L, nev=3, charges=CH32, Q='half', ks=None, want_vec=False, log=False):
    """Lowest nev levels per momentum n in one U(1) sector. Q='half' -> sum(charges)*L/(2*len) ... i.e. 3L/2 for spin-3/2.
    Returns list of (E, n) and optionally the ground-state full vector."""
    if charges is not None and Q == 'half':
        Q = int(round(L * (max(charges) + min(charges)) / 2))
    cache = {}
    out = []; best = (np.inf, None, None)
    for n in (range(L) if ks is None else ks):
        t = time.time()
        sec = Sector(h, 4, L, n, charges, Q, cache=cache)
        if want_vec:
            w, V = sec.lowest(nev, vecs=True)
            if w[0] < best[0] - 1e-10:
                best = (w[0], n, sec.to_full(V[:, 0]))
        else:
            w = sec.lowest(nev)
        out += [(float(e), n) for e in w]
        if log:
            print(f'   L={L} n={n} dim={sec.dim} {time.time()-t:.1f}s', flush=True)
    return (out, best) if want_vec else out


def summarize(spec, L):
    lv = sorted(spec)
    E0, n0 = lv[0]
    tol = 1e-7 * max(1, abs(E0))
    deg = sum(1 for e, n in lv if e - E0 < tol)
    gsk = sorted({n for e, n in lv if e - E0 < tol})
    dk = []
    for sgn in (1, -1):
        c = [e for e, n in lv if n == (n0 + sgn) % L]
        if c:
            dk.append(min(c) - E0)
    v = L * min(dk) / (2 * np.pi) if dk else np.nan
    exc = [e for e, n in lv if e - E0 > tol]
    gap = (min(exc) - E0) if exc else np.nan
    return dict(L=L, E0=E0, e0=E0 / L, k0=n0, gsk=gsk, deg=deg, v=v, gap=gap, Lgap=L * gap)


def casimir_c(sa, sb, v):
    a, b = sa['L'], sb['L']
    return 6 * (sa['e0'] - sb['e0']) / (np.pi * v * (1 / b ** 2 - 1 / a ** 2))


def ent_c(psi, L, lmin=1):
    """Fit ring S(l) = (c/3) ln[(L/pi) sin(pi l/L)] + b (+ alternating (-1)^l term), l=lmin..L/2."""
    ells = np.arange(lmin, L // 2 + 1)
    S = entropies(psi, 4, L, ells)
    x = np.log(L / np.pi * np.sin(np.pi * ells / L))
    A = np.vstack([x / 3, np.ones_like(x)]).T
    c1 = np.linalg.lstsq(A, S, rcond=None)[0][0]
    A2 = np.vstack([x / 3, np.ones_like(x), (-1.0) ** ells]).T
    c2 = np.linalg.lstsq(A2, S, rcond=None)[0][0] if len(ells) > 3 else np.nan
    return float(c1), float(c2), S.tolist()


def analyse_point(h, Ls=(6, 8, 10), nev=3, charges=CH32, ent_L=None):
    specs = {}; best = None
    for L in Ls:
        if len(specs) >= 2:   # skip larger sizes if E0/L is exactly size independent (FM / classical product GS)
            e = [min(x[0] for x in specs[l]) / l for l in specs]
            if max(e) - min(e) < 1e-9:
                break
        if L == ent_L:
            specs[L], best = low_spectrum(h, L, nev, charges, want_vec=True)
        else:
            specs[L] = low_spectrum(h, L, nev, charges)
    Ls = sorted(specs)
    S = {L: summarize(specs[L], L) for L in Ls}
    out = dict(sizes=S)
    for i in range(len(Ls) - 1):
        a, b = Ls[i], Ls[i + 1]
        out[f'c_{a}_{b}'] = float(casimir_c(S[a], S[b], S[b]['v']))
    for i in range(len(Ls) - 2):  # period-4 safe pairs
        a, b = Ls[i], Ls[i + 2]
        out[f'c_{a}_{b}'] = float(casimir_c(S[a], S[b], S[b]['v']))
    if ent_L and ent_L in specs:
        if best is None:
            sp, best = low_spectrum(h, ent_L, 1, charges, want_vec=True)
        c1, c2, Sl = ent_c(best[2], ent_L)
        out['ent'] = dict(L=ent_L, c=c1, c_alt=c2, S=Sl, k0=best[1])
    return out
