"""Random-seed scan of COMPOSITE constructions at fixed (branch q, range R, seed order a).

A seed is a random Hermitian range-R operator at order a whose elements |r><c| (local window patterns, <= NMAX
particles, N-change parity = a mod 2) involve at least one locally non-P4 pattern (P4<->P4 pattern elements are
pure direct jets and are cancelled exactly by the counter-jet), with the admissibility rules
   a=5: any;   a=4: no P4-pattern <-> (P2 minus P4)-pattern;   a=3: one side must contain an adjacent pair.
composite.run() then cancels all order-4/5 changes on P4 with direct range-R counter-jets and lists the connected
order-6 elements of span > R.  Everything is linear in the seed at small lam, so a random seed probes the whole
seed space: zero span>R content for a random seed means zero for every seed of this class (to linear order)."""
import sys, json, time, itertools
import numpy as np
from rmicro import *
from composite import run
from counter import BRANCH

NMAX = 3


def pclass(q, R, p):
    """'P4', 'P2' (only an order-4-penalised gap), 'P' (gap 2, no adjacency), 'Q' (adjacency)."""
    occ = [j for j in range(R) if p >> j & 1]
    gaps = [occ[i + 1] - occ[i] for i in range(len(occ) - 1)]
    if any(g == 1 for g in gaps):
        return 'Q'
    if any(g == 2 for g in gaps):
        return 'P'
    if all(BRANCH[q]['ok'](g) for g in gaps):
        return 'P4'
    return 'P2'


def allowed(a, c1, c2):
    if c1 == 'P4' and c2 == 'P4':
        return False
    if a == 4 and {c1, c2} == {'P4', 'P2'}:
        return False
    if a == 3 and 'Q' not in (c1, c2):
        return False
    if a <= 2 and not (c1 == 'Q' and c2 == 'Q'):
        return False
    return True


def random_seed(q, R, a, rng, lam, anyparity=False):
    pats = [p for p in range(1 << R) if bin(p).count('1') <= NMAX]
    cls = {p: pclass(q, R, p) for p in pats}
    w = np.zeros((1 << R, 1 << R), complex)
    n = 0
    for r, c in itertools.combinations_with_replacement(pats, 2):
        dN = bin(r).count('1') - bin(c).count('1')
        if (not anyparity and dN % 2 != a % 2) or not allowed(a, cls[r], cls[c]):
            continue
        if r == c:
            w[r, r] += lam * rng.normal()
        else:
            z = lam * (rng.normal() + 1j * rng.normal())
            w[r, c] += z; w[c, r] += np.conj(z)
        n += 1
    return w, n


if __name__ == '__main__':
    q, L, R = map(int, sys.argv[1:4]); orders = [int(x) for x in sys.argv[4].split(',')]
    lam = float(sys.argv[5]); nseed = int(sys.argv[6]); anyp = len(sys.argv) > 7 and sys.argv[7] == 'anyparity'
    a = orders[0]
    rng = np.random.default_rng(1000 * q + 100 * R + sum(orders) + (7 if anyp else 0))
    out = []
    for s in range(nseed):
        t0 = time.time()
        seeds = {}; n = 0
        for o in orders:
            w, n_ = random_seed(q, R, o, rng, lam, anyp); seeds[o] = [w]; n += n_
        try:
            rep, extra = run(q, L, seeds, R, verbose=False)
        except AssertionError as e:
            out.append(dict(seed=s, error=str(e))); print('seed', s, 'error', e, flush=True); continue
        rep['n_elements'] = n; rep['time_s'] = time.time() - t0
        big = rep['span_gt_R']
        kinds = {}
        for e in big:
            v = float(np.hypot(*e["amp"])) / lam
            if v > 1e-2: kinds[e["kind"]] = max(kinds.get(e["kind"], 0), v)
        rep['span_gt_R_max_by_kind_over_lam'] = kinds
        out.append(rep)
        print('seed', s, 'elements', n, 'ct residuals', {k: v for k, v in rep.items() if 'residual' in k},
              'info', {k: rep['info_final'][k] for k in ('P4_dim', 'order3_on_P2', 'min_gap4')},
              'o4/o5 change', rep['order4_change'], rep['order5_change'],
              '| span>R by kind (/lam):', kinds, f'{rep["time_s"]:.1f}s', flush=True)
    tag = '-'.join(map(str, orders)) + ('_anyparity' if anyp else '')
    json.dump(out, open(f'scan_q{q}_L{L}_R{R}_a{tag}_lam{lam}.json', 'w'), indent=1, default=str)
