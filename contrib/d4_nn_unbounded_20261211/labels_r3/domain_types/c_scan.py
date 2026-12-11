"""Central-charge readings of kink liquids (effmodel_kinks) from ring ED in kink variables.

python3 c_scan.py KIND SIGN Q NU L1 L2 ... [--lam x]
  KIND potts|shift, SIGN +1|-1, Q phases, NU kink density as a fraction 'a/b' (N = L*a/b), L ring sizes.
Prints per L: ground energy, momentum, entanglement S(L/2), chord-fit c; then c_half between consecutive sizes
c_half = 3 (S_{L2}(L2/2) - S_{L1}(L1/2)) / ln(L2/L1)   [velocity-free; reads high at large c, see numerics README].
Uses numerics/tools/ed.py (SectorQ).  Claude Opus 5.5, 2026-12-11.
"""
import os, sys, time, argparse
os.environ.setdefault('NUMBA_NUM_THREADS', '1'); os.environ.setdefault('OMP_NUM_THREADS', '1')
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'numerics', 'tools'))
sys.path.insert(0, HERE)
import numpy as np
from fractions import Fraction
from ed import SectorQ
from effmodel_kinks import kink_bond


def ent_sparse(states, amps, d, L, ell):
    pw = d ** ell
    left = states % pw; right = states // pw
    ul, il = np.unique(left, return_inverse=True); ur, ir = np.unique(right, return_inverse=True)
    M = np.zeros((ul.size, ur.size), complex)
    np.add.at(M, (il, ir), amps)
    sv = np.linalg.svd(M, compute_uv=False)
    p = sv ** 2; p = p[p > 1e-14]; p /= p.sum()
    return float(-(p * np.log(p)).sum())


def charges_for(kind, q):
    if kind == 'shift':   # all kink flavour numbers conserved
        return np.array([[1 if (a == f) else 0 for f in range(1, q)] for a in range(q)])
    return np.array([[1 if a else 0] for a in range(q)])


def ground(h, q, L, N, kind, ks=None, nev=2):
    qloc = charges_for(kind, q)
    if kind == 'shift':
        # equal flavour content (requirement 2': all labels present); N must be divisible by q-1
        assert N % (q - 1) == 0
        Qs = [np.full(q - 1, N // (q - 1))]
    else:
        Qs = [np.array([N])]
    best = None
    for Q in Qs:
        cache = {}
        for n in (range(L) if ks is None else ks):
            sec = SectorQ(h, q, L, n, qloc, Q, reps_cache=cache)
            if sec.dim == 0:
                continue
            w, V = sec.lowest(nev, vecs=True)
            if best is None or w[0] < best[0] - 1e-9:
                best = (w[0], n, sec, V[:, 0], w)
    return best


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('kind'); ap.add_argument('sign', type=float); ap.add_argument('q', type=int)
    ap.add_argument('nu'); ap.add_argument('L', type=int, nargs='+'); ap.add_argument('--lam', type=float, default=None)
    ap.add_argument('--ks', type=str, default=None)
    a = ap.parse_args()
    nu = Fraction(a.nu)
    h = kink_bond(a.q, a.kind, lam=a.lam, sign=a.sign)
    prev = None
    for L in a.L:
        N = int(L * nu)
        t0 = time.time()
        ks = None if a.ks is None else [int(x) for x in a.ks.split(',')]
        E, n, sec, v, w = ground(h, a.q, L, N, a.kind, ks)
        st, am = sec.to_full_states(v)
        ells = list(range(1, L // 2 + 1))
        S = [ent_sparse(st, am, a.q, L, l) for l in ells]
        x = np.log(L / np.pi * np.sin(np.pi * np.array(ells) / L))
        sel = np.array(ells) >= 2
        cch = 3 * np.polyfit(x[sel], np.array(S)[sel], 1)[0]
        line = f'{a.kind} sign={a.sign:+.0f} q={a.q} nu={a.nu} L={L} N={N} E0={E:.6f} e={E/L:.6f} k={n} gap_k={w[1]-w[0]:.4f} S_half={S[-1]:.4f} c_chord={cch:.3f}'
        if prev is not None:
            line += f' c_half({prev[0]}->{L})={3*(S[-1]-prev[1])/np.log(L/prev[0]):.3f}'
        print(line + f' dim={sec.dim} t={time.time()-t0:.0f}s', flush=True)
        prev = (L, S[-1])
