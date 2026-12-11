"""Find a two-step composite with no linear span>R contamination: main pair (Wa, Wb) plus a combination of auxiliary
order-3 jets (range <= R) chosen by least squares to cancel the linear span>R content; then test the combination.
Usage: python lincancel.py CASE L"""
import sys, json, itertools
import numpy as np
from family import cluster_op
from composite import run

CASES = {}
# q=1, R=6: Wa = A x->x+1, create x+4, cond n_{x+5};  Wb = annihilate {x+4,x+5}, create x+8
def q1R6():
    Wa = cluster_op([0], [1, 4], cond=[5])[0]
    Wb = cluster_op([4, 5], [8])[0]
    aux = {}
    for K in itertools.combinations(range(3, 8), 2):            # 2-clusters, window K u {x+8} within 6
        for exact in (True, False):
            w, width = cluster_op(K, [8], exact=exact)
            if width <= 6:
                aux[f'K{K}{"x" if exact else ""}'] = w
    for K in itertools.combinations(range(3, 8), 4):            # 4-clusters
        w, width = cluster_op(K, [8])
        if width <= 6:
            aux[f'K{K}x'] = w
    return 1, 6, Wa, Wb, aux
CASES['q1R6'] = q1R6

# q=3, R=6: Wa = A x->x-1 and create {x+2,x+3,x+4} (NOT conditioned on B; window x-1..x+4); Wb = annihilate {x+2..x+5}, create x+6
def q3R6():
    Wa = cluster_op([0], [-1, 2, 3, 4])[0]
    Wb = cluster_op([2, 3, 4, 5], [6])[0]
    aux = {}
    for Kp in itertools.combinations(range(1, 5), 3):           # other unconditioned Wa-like jets
        w, width = cluster_op([0], [-1] + list(Kp))
        if width <= 6 and Kp != (2, 3, 4):
            aux[f'Wa{Kp}'] = w
    for K in itertools.combinations(range(1, 6), 4):            # 4-clusters -> x+6
        w, width = cluster_op(K, [6])
        if width <= 6 and K != (2, 3, 4, 5):
            aux[f'Wb{K}'] = w
    for K in itertools.combinations(range(1, 6), 2):            # 2-clusters -> x+6
        w, width = cluster_op(K, [6])
        if width <= 6:
            aux[f'Wb{K}'] = w
    return 3, 6, Wa, Wb, aux
CASES['q3R6'] = q3R6


def content(q, L, R, ws, lam):
    rep, _ = run(q, L, {3: [lam * w for w in ws]}, R, verbose=False)
    return {str((e['inp'], e['out'])): complex(*e['amp']) for e in rep['span_gt_R']}, rep


if __name__ == '__main__':
    case = sys.argv[1]; L = int(sys.argv[2])
    q, R, Wa, Wb, aux = CASES[case]()
    lam = 1e-2
    base, _ = content(q, L, R, [Wa, Wb], lam)
    print('main pair content (/lam):', {k: round((v / lam).real, 4) for k, v in base.items() if abs(v) / lam > 1e-6})
    vecs = {}
    for n, w in aux.items():
        c, _ = content(q, L, R, [w], lam)
        vecs[n] = {k: v / lam for k, v in c.items() if abs(v) / lam > 1e-6}
        print(n, {k: round(v.real, 4) for k, v in vecs[n].items()}, flush=True)
    # linear part of the main pair (quadratic exchange removed by symmetric difference at +-lam)
    bm, _ = content(q, L, R, [-Wa, -Wb], lam)
    lin_main = {k: (base.get(k, 0) - bm.get(k, 0)) / (2 * lam) for k in set(base) | set(bm)}
    keys = sorted(set(lin_main) | set(k for v in vecs.values() for k in v))
    names = list(vecs)
    A = np.array([[vecs[n].get(k, 0) for n in names] for k in keys])
    b = -np.array([lin_main.get(k, 0) for k in keys])
    x, *_ = np.linalg.lstsq(A, b, rcond=None)
    resid = np.abs(A @ x - b).max(initial=0)
    print('linear cancellation residual:', resid)
    print('coefficients:', {n: round(float(np.real(c)), 6) for n, c in zip(names, x) if abs(c) > 1e-9})
    json.dump(dict(case=case, L=L, lin_main={k: [v.real, v.imag] for k, v in lin_main.items()},
                   aux={n: {k: [v.real, v.imag] for k, v in d.items()} for n, d in vecs.items()},
                   coef={n: [float(np.real(c)), float(np.imag(c))] for n, c in zip(names, x)}, residual=float(resid)),
              open(f'lincancel_{case}_L{L}.json', 'w'), indent=1)
    if resid < 1e-8:
        Wtot = Wb + sum(np.real(c) * aux[n] if aux[n].shape == Wb.shape else 0 for n, c in zip(names, x))
        ws = [Wa, Wb] + [float(np.real(c)) * aux[n] for n, c in zip(names, x) if abs(c) > 1e-9]
        for lamt in (0.1, 0.2):
            c, rep = content(q, L, R, ws, lamt)
            print('combined lam', lamt, {k: np.round(v, 6) for k, v in c.items() if abs(v) > 1e-9},
                  'o4/o5', rep['order4_change'], rep['order5_change'])
