"""Priority 2: grading-preserving composites at eps^7, eps^8 (own builder/hierarchy).
Gadgets:
  q1_heavy_R8 (ordercount): eps^3 [-2,5]: {0,5}->{-2..2};  eps^3 [-3,4]: {-2..2}->{-3,4}  (no counterterms claimed needed)
  q3_heavy_R7 (ordercount, grading broken, DeltaN=4 at eps^3): [-1,5]: {0,5}->{-1,1..5}; [1,6]: {1..5}->{6}
  q3_S (construction): local matrices loaded from construction/final_q3_S_L17_jets.npz (orders 3,3,5,6), lambda=sqrt(128)
Window convention (ordercount): all other window sites empty in both in and out."""
import sys, json, time, numpy as np
import advhier
from advhier import heff, classify, summarize, irreducible, irr_summary


def win(lo, hi, ins, outs, amp):
    offs = tuple(range(lo, hi + 1))
    return (offs, tuple(int(o in ins) for o in offs), tuple(int(o in outs) for o in offs), amp)


def local_spec(w):
    R = int(round(np.log2(w.shape[0]))); offs = tuple(range(R)); sp = []
    for r, c in np.argwhere(np.abs(w) > 1e-13):
        if r < c: continue
        amp = w[r, c] / (2 if r == c else 1)
        sp.append((offs, tuple((c >> j) & 1 for j in offs), tuple((r >> j) & 1 for j in offs), complex(amp).real))
    return sp


def gadget(name):
    if name == 'q1_heavy_R8':
        return 1, {3: [win(-2, 5, [0, 5], [-2, -1, 0, 1, 2], 1.0), win(-3, 4, [-2, -1, 0, 1, 2], [-3, 4], 1.0)]}
    if name == 'q3_heavy_R7':
        return 3, {3: [win(-1, 5, [0, 5], [-1, 1, 2, 3, 4, 5], 1.0), win(1, 6, [1, 2, 3, 4, 5], [6], 1.0)]}
    if name.startswith('q3_S'):
        d = np.load('../construction/final_q3_S_L17_jets.npz')
        ex = {3: local_spec(d['order3_0']) + local_spec(d['order3_1']), 5: local_spec(d['order5_0'])}
        if name == 'q3_S':
            ex[6] = local_spec(d['order6_0'])
        return 3, ex
    raise KeyError(name)


if __name__ == '__main__':
    name = sys.argv[1]; L = int(sys.argv[2])
    if len(sys.argv) > 3: advhier.NCAP = int(sys.argv[3])
    q, ex = gadget(name); m = 3 if q == 3 else 4
    t0 = time.time()
    w, h0, i0 = heff(L, q, {})
    w1, h1, i1 = heff(L, q, ex)
    assert (w == w1).all(), 'P4 changed'
    out = dict(name=name, L=L, info={k: str(v) for k, v in i1.items()})
    print(name, L, i1, flush=True)
    for j, k in enumerate((6, 7, 8)):
        D = h1[j] - h0[j]
        out[k] = summarize(classify(w, D, L, m, Nmax=2))
        out[f'{k}_irr8'] = irr_summary(irreducible(w, D, L, m, 8, Nmax=3))
        print('order', k, flush=True)
        for c, v in out[k].items(): print('   ', c, 'n', v['n'], 'max', round(float(v['max']), 4), 'ex', v['example'], flush=True)
        print('   IRREDUCIBLE at range 8:', out[f'{k}_irr8'], flush=True)
    out['time'] = time.time() - t0
    json.dump(out, open(f'comp_{name}_L{L}.json', 'w'), default=str, indent=1)
    print('time', out['time'])
