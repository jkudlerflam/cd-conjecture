"""Shared helpers for the hierarchy workstream (imports the round-1 numerics tools)."""
import os, sys
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('NUMBA_NUM_THREADS', '1')
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'numerics', 'tools'))
sys.path.insert(0, os.path.join(ROOT, 'candidates'))
import numpy as np


def obc_c(S, L, lo=None):
    """c from open-chain S(l) (bond l between sites l-1,l, l=1..L-1): fit S = (c/6) ln[(2L/pi) sin(pi l/L)] + b
    + a*cos-like oscillation removed by averaging over neighbouring bonds (window 4).  lo: min distance to edge."""
    S = np.asarray(S); l = np.arange(1, L)
    lo = lo or max(2, L // 8)
    # smooth oscillations (incommensurate Friedel) with a running mean of width w
    w = 4
    Ss = np.convolve(S, np.ones(w) / w, mode='same')
    x = np.log(2 * L / np.pi * np.sin(np.pi * l / L))
    sel = (l >= lo + w) & (l <= L - lo - w)
    p = np.polyfit(x[sel], Ss[sel], 1)
    return 6 * p[0]
