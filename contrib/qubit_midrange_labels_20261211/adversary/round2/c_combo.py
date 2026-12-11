"""Claim C: q=1 combination q1_heavy_R8 (eps^3 x2, exchange) + q1_Rprime_swap02_R7 (eps^5 x2, 0<->2 swap)
+ contact-equalising diagonal eps^6 jets (n_x n_{x+g}, empty interior, g=5,6,7), in the adversary's own
hierarchy (advhier.py, round 1).  Reports per order 6,7,8 the change vs the bare NN chain, its classification,
the irreducible-at-range-8 part, and the CROSS terms D(all) - D(heavy) - D(swap) - D(diag).
usage: python c_combo.py L [NCAP] [a b v]   (a = heavy jet amp, b = swap jet amp, v = diag scale)"""
import sys, os, json, time, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import advhier
from advhier import heff, classify, summarize, irreducible, irr_summary


def win(lo, hi, ins, outs, amp):
    offs = tuple(range(lo, hi + 1))
    return (offs, tuple(int(o in ins) for o in offs), tuple(int(o in outs) for o in offs), amp)


SWAP = os.environ.get('SWAP', 'R7')


def specs(a=1.0, b=1.0, v=1.0):
    heavy = {3: [win(-2, 5, [0, 5], [-2, -1, 0, 1, 2], a), win(-3, 4, [-2, -1, 0, 1, 2], [-3, 4], a)]}
    if SWAP == 'R7':     # ordercount q1_Rprime_swap02_R7: Delta N = 0 at eps^5 -> breaks N-parity grading
        swap = {5: [win(0, 6, [0, 6], [0, 3], b), win(-2, 4, [-2, 4], [0, 3], b)]}
    else:                # 'K8' (new, adversary): grading-kept range-8 route {0,6}->{-1,2,5}<-{-2,4}, Delta N = 1
        swap = {5: [win(-1, 6, [0, 6], [-1, 2, 5], b), win(-2, 5, [-2, 4], [-1, 2, 5], b)]}
    # diagonal: pattern_op adds amp and conj(amp) on the diagonal -> amp/2 gives n n * amp
    dv = {5: -16 / 3, 6: -20 / 3, 7: -2.0}
    diag = {6: [win(0, g, [0, g], [0, g], v * x / 2) for g, x in dv.items()]}
    return heavy, swap, diag


def merge(*ds):
    out = {}
    for d in ds:
        for k, v in d.items(): out.setdefault(k, []).extend(v)
    return out


if __name__ == '__main__':
    L = int(sys.argv[1])
    if len(sys.argv) > 2 and sys.argv[2] != '-': advhier.NCAP = int(sys.argv[2])
    a, b, v = (float(x) for x in sys.argv[3:6]) if len(sys.argv) > 5 else (1.0, 1.0, 1.0)
    q, m = 1, 4
    t0 = time.time()
    heavy, swap, diag = specs(a, b, v)
    cases = dict(base={}, heavy=heavy, swap=swap, diag=diag, all=merge(heavy, swap, diag))
    H = {}
    for name, ex in cases.items():
        w, h, info = heff(L, q, ex)
        H[name] = h
        if name == 'base': w0 = w
        assert (w == w0).all(), 'P4 changed by ' + name
        print(name, {k: info[k] for k in ('o1', 'o3', 'gap2', 'gap4', 'F4', 'F5', 'dims')}, round(time.time() - t0, 1), flush=True)
    out = dict(SWAP=SWAP, L=L, a=a, b=b, v=v, NCAP=advhier.NCAP)
    for j, k in enumerate((6, 7, 8)):
        out[k] = {}
        for name in ('heavy', 'swap', 'diag', 'all'):
            D = H[name][j] - H['base'][j]
            out[k][name] = dict(cls=summarize(classify(w0, D, L, m, Nmax=2)),
                                irr8=irr_summary(irreducible(w0, D, L, m, 8, Nmax=3)))
        X = H['all'][j] - H['heavy'][j] - H['swap'][j] - H['diag'][j] + 2 * H['base'][j]
        out[k]['cross'] = dict(max=float(np.abs(X).max()), cls=summarize(classify(w0, X, L, m, Nmax=2)) if np.abs(X).max() > 1e-8 else {},
                               irr8=irr_summary(irreducible(w0, X, L, m, 8, Nmax=3)))
        print('=== order', k, flush=True)
        for name, d in out[k].items():
            print('  [%s]' % name, flush=True)
            if 'max' in d: print('    cross max', d['max'])
            for c, vv in d['cls'].items():
                print('    ', c, 'n', vv['n'], 'max', round(float(vv['max']), 4), 'ex', vv['example'], flush=True)
            print('     IRR8:', {c: (x['n'], round(x['max'], 4), x['ex']) for c, x in d['irr8'].items()}, flush=True)
    out['time'] = time.time() - t0
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(out, open(os.path.join(here, f'c_combo_{SWAP}_L{L}_b{b}.json'), 'w'), default=str, indent=1)
    print('time', out['time'])
