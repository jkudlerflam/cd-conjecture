"""Linear span>R content (per unit amplitude) of a family of order-3 cluster jets, and of candidate pairs.
Usage: python family.py q L R spec   with spec in {q3_Wb, q3_Wa, q1R6_Wb, ...} (see FAMILIES)."""
import sys, json, itertools
import numpy as np
from rmicro import term
from composite import run


def cluster_op(K, create, exact=True, cond=()):
    """annihilate sites K, create sites `create`, require n=1 on `cond`; exact: (1-n) on the other window sites."""
    sites = list(K) + list(create) + list(cond)
    lo, hi = min(sites), max(sites); width = hi - lo + 1
    fac = {s - lo: 'A' for s in K}
    fac.update({s - lo: 'C' for s in create}); fac.update({s - lo: 'N' for s in cond})
    if exact:
        for j in range(width):
            fac.setdefault(j, 'E')
    return term(width, 1., fac), width


def families(q, R):
    F = {}
    if q == 3:
        # Wb: annihilate a 4-cluster K inside [x, x+5] (contains no x+6), create x+6;  window <= R
        for K in itertools.combinations(range(0, 6), 4):
            w, width = cluster_op(K, [6])
            if width <= R:
                F[f'Wb{K}'] = w
        # Wa: A x -> x-1, create K' (3 sites in [x+1, x+4]), conditioned on B at x+5 (window x-1..x+5 = 7)
        for Kp in itertools.combinations(range(1, 5), 3):
            w, width = cluster_op([0], [-1] + list(Kp), cond=[5])
            if width <= R:
                F[f'Wa{Kp}'] = w
    return F


if __name__ == '__main__':
    q, L, R = map(int, sys.argv[1:4]); lam = 1e-2
    F = families(q, R)
    res = {}
    for name, w in F.items():
        rep, _ = run(q, L, {3: [lam * w]}, R, verbose=False)
        v = {str((e['inp'], e['out'])): [e['amp'][0] / lam, e['amp'][1] / lam] for e in rep['span_gt_R']
             if np.hypot(*e['amp']) / lam > 1e-6}
        res[name] = dict(span_gt_R=v, o45=[rep['order4_change'], rep['order5_change']],
                         ct={k: rep[k] for k in rep if 'residual' in k})
        print(name, {k: round(x[0], 4) for k, x in v.items() if abs(x[0]) > 0.05 or abs(x[1]) > 0.05}, flush=True)
    json.dump(res, open(f'family_q{q}_L{L}_R{R}.json', 'w'), indent=1)
