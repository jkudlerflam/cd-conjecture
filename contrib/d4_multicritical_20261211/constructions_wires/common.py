"""Shared helpers for constructions_wires (Claude Opus 5.5, 2026-12-11).
Imports the sibling team's momentum ED (read-only) from d4_nn_unbounded_20261211/numerics/tools."""
import os, sys, time
for v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(v, '1')
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.join(HERE, '..', '..', 'd4_nn_unbounded_20261211', 'numerics', 'tools')
sys.path.insert(0, TOOLS)
from ed import Sector, SectorQ, entropies  # noqa

def spin_ops(s):
    m = np.arange(s, -s - 1, -1)
    Sz = np.diag(m).astype(complex)
    Sp = np.zeros((len(m), len(m)), complex)
    for i in range(1, len(m)):
        Sp[i - 1, i] = np.sqrt(s * (s + 1) - m[i] * (m[i] + 1))
    return (Sp + Sp.T) / 2, (Sp - Sp.T) / (2j), Sz

SX, SY, SZ = spin_ops(1.5)
SS = sum(np.kron(a, a) for a in (SX, SY, SZ)).real

def projectors32():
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

def swap(d=4):
    P = np.zeros((d * d, d * d))
    for a in range(d):
        for b in range(d):
            P[b * d + a, a * d + b] = 1
    return P

def check_charges(h, q, d=4):
    """q: d x m integer charges. True if bond conserves them."""
    q = np.asarray(q).reshape(d, -1)
    tot = np.array([q[a] + q[b] for a in range(d) for b in range(d)])
    for col in range(tot.shape[1]):
        D = np.diag(tot[:, col].astype(float))
        if not np.allclose(D @ h - h @ D, 0, atol=1e-10):
            return False
    return True

def low_levels(h, L, q, Q, nev=4, ks=None, d=4):
    """Lowest nev levels in each momentum sector n of charge sector Q.  Returns list (E, n)."""
    out = []; cache = {}
    for n in (range(L) if ks is None else ks):
        if q is None:
            sec = Sector(h, d, L, n, None, None, cache=cache)
        else:
            sec = SectorQ(h, d, L, n, q, Q, reps_cache=cache)
        w = sec.lowest(nev, tol=1e-8)
        out += [(float(e), n) for e in w]
    return out

def casimir(e0a, La, e0b, Lb, v):
    """c from E0/L = e - pi c v/(6 L^2)."""
    return 6 * (e0a / La - e0b / Lb) / (np.pi * v * (1 / Lb ** 2 - 1 / La ** 2))
