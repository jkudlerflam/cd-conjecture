"""Ring ground-state entanglement from ED.  S(l) = (c/3) ln[(L/pi) sin(pi l/L)] + b, l = 1..L/2.
python entring.py MODEL L [--n k] [--Q q]  (momentum sector n of the ground state; default: scan all sectors)
Prints the chord fit over l>=2 and the slope between l=L/2-1 and L/2.  Small L: strong corrections (see README)."""
import os, sys, argparse, json
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from ed import Sector, entropies
from edscan import load_model

def ring_ent(h, L, n=None, charges=None, Q=None, d=4):
    cache = {}
    best = None
    for k in ([n] if n is not None else range(L)):
        sec = Sector(h, d, L, k, charges, Q, cache=cache)
        w, V = sec.lowest(2, vecs=True)
        if best is None or w[0] < best[0] - 1e-10:
            best = (w[0], k, sec, V[:, 0], w)
    E, k, sec, v, w = best
    psi = sec.to_full(v)
    ells = np.arange(1, L // 2 + 1)
    S = entropies(psi, d, L, ells)
    x = np.log(L / np.pi * np.sin(np.pi * ells / L))
    sel = ells >= 2
    c = 3 * np.polyfit(x[sel], S[sel], 1)[0]
    return dict(E0=E, k=k, S=S.tolist(), c_chord=c, split=float(w[1] - w[0]))

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('model'); ap.add_argument('L', type=int, nargs='+')
    ap.add_argument('--n', type=int); ap.add_argument('--Q', default=None, help="int or 'half'")
    a = ap.parse_args()
    h, info = load_model(a.model)
    ch = info.get('charges') if a.Q is not None else None
    for L in a.L:
        Q = None if a.Q is None else (L * (min(ch) + max(ch)) // 2 if a.Q == 'half' else int(a.Q))
        r = ring_ent(h, L, a.n, ch, Q)
        print(L, json.dumps(r), flush=True)
