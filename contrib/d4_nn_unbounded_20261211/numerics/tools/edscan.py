"""Ring ED scan: low spectrum in every momentum sector (optionally one U(1) sector), Casimir c, velocity, towers.

python edscan.py MODEL L1 L2 ... [--nev 4] [--Q auto|none|int] [--out file.json]
MODEL = calibration name in models.CALIB, or path to a candidate .py defining bond() (16x16, or (h, info)).

Estimators (all [numerical], finite size):
  E0(L) = e_inf L - pi c v / (6 L)  (+ O(1/L^3)).  Pairs of sizes give c*v; v from the lowest excitation at
  Delta k = +-2 pi/L relative to the ground-state momentum (taken in the ground state's U(1) sector if --Q given):
  v_L = L (E_1(k0+2pi/L) - E0) / (2 pi), i.e. assumes that level is a stress-tensor/current descendant (x=1).
  c_cas(L1,L2) = 6 (e(L1)-e(L2)) / (pi v (1/L2^2 - 1/L1^2)) with e = E0/L, v = v at the larger L.
"""
import os, sys, json, time, importlib.util, argparse
os.environ.setdefault('OMP_NUM_THREADS', '2'); os.environ.setdefault('NUMBA_NUM_THREADS', '2')
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ed import Sector
import models


def load_model(name):
    if name in models.CALIB:
        return models.CALIB[name]()
    spec = importlib.util.spec_from_file_location('cand', name)
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    r = mod.bond()
    if isinstance(r, tuple):
        h, info = r
    else:
        h, info = r, {}
    info = dict(info) if info else {}
    if 'charges' not in info and hasattr(mod, 'charges'):
        info['charges'] = mod.charges() if callable(mod.charges) else mod.charges
    info.setdefault('charges', None); info.setdefault('c', None)
    return np.asarray(h, complex), info


def ring_spectrum(h, L, nev=4, charges=None, Qs=None, d=4, log=True, ks=None):
    """Return list of (E, n, Q) of the nev lowest levels per (n, Q) sector."""
    out = []
    cache = {}
    Qlist = [None] if (charges is None or Qs is None) else Qs
    for Q in Qlist:
        for n in (range(L) if ks is None else [k % L for k in ks]):
            t = time.time()
            sec = Sector(h, d, L, n, charges if Q is not None else None, Q, cache=cache)
            w = sec.lowest(nev)
            out += [(float(e), n, Q) for e in w]
            if log:
                print(f'  L={L} Q={Q} n={n} dim={sec.dim} t={time.time()-t:.1f}s E0={w[0] if len(w) else None}', flush=True)
    return out


def analyse(spec_by_L, L_list, period=1):
    res = {}
    for L in L_list:
        lv = sorted(spec_by_L[L])
        E0, n0, Q0 = lv[0]
        # degeneracy of ground state
        deg = sum(1 for e, n, Q in lv if e - E0 < 1e-8 * max(1, abs(E0)))
        dk = []
        for sgn in (+1, -1):
            nn = (n0 + sgn) % L
            cand = [e for e, n, Q in lv if n == nn and (Q == Q0) and e > E0 - 1e-12]
            if cand:
                dk.append(min(cand) - E0)
        v = L * min(dk) / (2 * np.pi) if dk else np.nan
        exc = [(e, n, Q) for e, n, Q in lv if e - E0 > 1e-8 * max(1, abs(E0))]
        gap = (exc[0][0] if exc else np.inf) - E0
        # v2: first descendant of the lowest excitation phi: E_min(k_phi +- 2pi/L, same Q) - E_phi  (assumes L_{-1}phi)
        v2 = np.nan
        if exc:
            e1, n1, Q1 = exc[0]
            d2 = [min([e for e, n, Q in lv if n == (n1 + s) % L and Q == Q1 and e > e1 - 1e-12] + [np.inf]) - e1 for s in (1, -1)]
            if np.isfinite(min(d2)):
                v2 = L * min(d2) / (2 * np.pi)
        res[L] = dict(E0=E0, e0=E0 / L, k0=n0, Q0=Q0, deg=deg, v=v, v2=v2, gap=gap, Lgap=L * gap,
                      x1=(L * gap / (2 * np.pi * v) if v > 0 else np.nan))
    Ls = sorted(L_list)
    pairs = []
    for b in Ls:   # pair each L with the next smaller size in the same residue class mod period
        prev = [a for a in Ls if a < b and (b - a) % period == 0]
        if prev:
            pairs.append((max(prev), b))
    for a, b in pairs:
        ea, eb = res[a]['e0'], res[b]['e0']
        cv = 6 * (ea - eb) / (np.pi * (1 / b ** 2 - 1 / a ** 2))
        res[b]['cv'] = cv
        res[b]['c_cas'] = cv / res[b]['v']
        res[b]['c_cas2'] = cv / res[b]['v2']
        res[b]['pair'] = (a, b)
    return res


def towers(spec, L, v, nmax=12):
    lv = sorted(spec)
    E0 = lv[0][0]
    return [(round((e - E0) * L / (2 * np.pi * v), 4), n if n <= L // 2 else n - L, Q) for e, n, Q in lv[:nmax]]


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('model'); ap.add_argument('Ls', type=int, nargs='+')
    ap.add_argument('--nev', type=int, default=4)
    ap.add_argument('--Q', default='none', help="'none', 'all', 'half', or comma list of charges")
    ap.add_argument('--out', default=None)
    ap.add_argument('--period', type=int, default=1, help='compare only sizes congruent mod period')
    ap.add_argument('--ks', default=None, help='comma list of momentum indices n (negative ok); default all')
    a = ap.parse_args()
    h, info = load_model(a.model)
    charges = info.get('charges')
    spec_by_L = {}
    for L in a.Ls:
        Qs = None
        if a.Q != 'none' and charges is not None:
            qmin, qmax = L * min(charges), L * max(charges)
            if a.Q == 'all':
                Qs = list(range(qmin, qmax + 1))
            elif a.Q == 'half':   # sectors nearest half filling, +-1
                m = (qmin + qmax) // 2
                Qs = [m - 1, m, m + 1]
            else:
                Qs = [int(x) for x in a.Q.split(',')]
        t = time.time()
        spec_by_L[L] = ring_spectrum(h, L, a.nev, charges, Qs, ks=None if a.ks is None else [int(x) for x in a.ks.split(',')])
        print(f'L={L} done {time.time()-t:.0f}s', flush=True)
    res = analyse(spec_by_L, a.Ls, a.period)
    print(json.dumps({str(k): v for k, v in res.items()}, indent=1, default=float))
    Lmax = max(a.Ls)
    print('towers at L=%d (x = (E-E0) L/(2 pi v), momentum n, Q):' % Lmax, towers(spec_by_L[Lmax], Lmax, res[Lmax]['v']))
    if a.out:
        json.dump(dict(model=a.model, info={k: v for k, v in info.items() if k != 'charges'}, res={str(k): v for k, v in res.items()},
                       spec={str(L): s for L, s in spec_by_L.items()}), open(a.out, 'w'), default=float)


def reanalyse(path, period=1, Ls=None):
    d = json.load(open(path))
    spec = {int(L): [tuple(x) for x in s] for L, s in d['spec'].items()}
    Ls = sorted(spec) if Ls is None else Ls
    return analyse(spec, Ls, period), spec
