"""(b) DIRECT eps^6 exchange jets.  q=3: J sum_x (b^dag_{x-1} b_x b_{x+5} b^dag_{x+6} + h.c.)   [range 8]
q=1: J sum_x (b_x b^dag_{x+1} b_{x+5} b^dag_{x+8} + b^dag_{x-3} b_x b^dag_{x+4} b_{x+5} + h.c.) [range 9]
Computes h6, h7, h8 with and without the jet; classifies the change (all N); two-particle tables."""
import sys, json, time
import numpy as np
from rmicro import *
from analyze import classify_matrix, two_body


def jet(q, J=1.0):
    if q == 3:
        return [term(8, J, {0: 'C', 1: 'A', 6: 'A', 7: 'C'})]
    return [term(9, J, {0: 'A', 1: 'C', 5: 'A', 8: 'C'}), term(9, J, {0: 'C', 3: 'A', 7: 'C', 8: 'A'})]


if __name__ == '__main__':
    q = int(sys.argv[1]); L = int(sys.argv[2]); J = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
    order = int(sys.argv[4]) if len(sys.argv) > 4 else 8
    m = 4 if q == 1 else 3
    t0 = time.time()
    Jd = default_jets(q)
    w0, h0, *_ = heff_H(lambda e: build(L, Jd, {}, order, e), order)
    w1, h1, A, B, info = heff_H(lambda e: build(L, Jd, {6: jet(q, J)}, order, e), order)
    assert (w0 == w1).all()
    out = dict(q=q, L=L, J=J, info={k: v for k, v in info.items() if k != 'herm_err'}, herm_err=info['herm_err'])
    # exactness of the eps^6 change: = P4 W P4
    Wfull = sum(ring_local(L, w) for w in jet(q, J)).tocsr()
    PWP = Wfull[w0][:, w0].toarray()
    out['order6_change_minus_PWP'] = maxabs(h1[0] - h0[0] - PWP)
    for j in range(len(h1)):
        D = h1[j] - h0[j]
        cls, ob = classify_matrix(w0, D, L, m)
        out[f'order{6+j}_change'] = dict(classes=cls, onebody=ob, max=maxabs(D),
                                         two_body={k: v for k, v in two_body(w0, D, L, m).items()})
        print(f'order {6+j}: max change {maxabs(D):.3g}', cls, 'one-body', ob, flush=True)
    # translation-reduced list of order-7 elements out of two-particle states (N-changing by parity)
    from analyze import occ
    nn = np.array([bin(int(s)).count('1') for s in w0])
    D7 = h1[1] - h0[1]; red = {}
    for i in np.flatnonzero(nn == 2):
        I = occ(w0[i], L)
        for f in np.flatnonzero(np.abs(D7[:, i]) > 1e-8):
            Fo = occ(w0[f], L); pts = sorted(set(I) | set(Fo)); best = None
            for p in pts:
                rel = sorted((y - p) % L for y in pts)
                if best is None or rel[-1] < best[0]:
                    best = (rel[-1], p)
            p = best[1]
            key = str((tuple(sorted((y - p) % L for y in I)), tuple(sorted((y - p) % L for y in Fo))))
            red.setdefault(key, []).append(complex(D7[f, i]))
    out['order7_from_N2'] = {k: [float(np.mean(v).real), float(np.mean(v).imag), len(v)] for k, v in sorted(red.items())}
    out['time_s'] = time.time() - t0
    json.dump(out, open(f'direct_q{q}_L{L}_J{J}.json', 'w'), indent=1)
    print('time', out['time_s'], 'order6 - PWP', out['order6_change_minus_PWP'])
