"""Adversary: independent brute force of codes/ family F (minimal gate, Theorem-1 conditions), no SAT, no import of
codes/ code.  For every frame (l, D with 0 in D, constants c (all, no flip symmetry), window [s, s+r) with
s <= 0 and s+r > l+max D) and every alphabet A (|A| = d) check EXCL, FIELD, CONS (and SPACING unless --nospacing)
for the minimal gate T(A) by enumerating all strings on the union of two windows.
Usage: python3 codes_brute.py d r [--nospacing] [--lmax L]  -> number of frames, alphabets tested, hits
"""
import itertools, sys, json


def words_of(l, D, c, A):
    nonD = [q for q in range(l) if q not in D]
    out = []
    for a in A:
        w = [0] * l
        for k, q in enumerate(D): w[q] = (a >> (len(D) - 1 - k)) & 1
        for k, q in enumerate(nonD): w[q] = c[k]
        out.append(tuple(w))
    return out


def gate_set(l, W, s, e):
    k0, k1 = s // l, (e - 1) // l
    T = set()
    for labs in itertools.product(range(len(W)), repeat=k1 - k0 + 1):
        bits = [b for a in labs for b in W[a]]
        T.add(tuple(bits[s - k0 * l:e - k0 * l]))
    return T


def check(l, D, W, s, e, spacing):
    r = e - s
    T = gate_set(l, W, s, e)
    F0 = set(D) | set(l + q for q in D)
    wD = {w: tuple(w[q] for q in D) for w in W}
    labels = sorted(set(wD.values()))
    for delta in range(-(r - 1), r):
        lo = min(s, s + delta); hi = max(e, e + delta)
        n = hi - lo
        free = [p for p in range(lo, hi) if not (s <= p < e)]
        Fd1 = set(delta + q for q in D); Fd2 = set(delta + l + q for q in D)
        for t in T:
            for fb in itertools.product((0, 1), repeat=len(free)):
                x = {}
                for k, p in enumerate(range(s, e)): x[p] = t[k]
                for k, p in enumerate(free): x[p] = fb[k]
                on_d = tuple(x[p] for p in range(s + delta, e + delta)) in T
                if delta != 0 and on_d:
                    ad = abs(delta)
                    if ad < l: return 'EXCL'
                    if spacing and l < ad < 2 * l: return 'SPACING'
                    for G1 in (set(D), set(l + q for q in D)):
                        for G2 in (Fd1, Fd2):
                            if (G1 & G2) and G1 != G2: return 'FIELD'
                # CONS: rewrite fields of window 0 to any labels in A x A
                if not (F0 & set(range(s + delta, e + delta))) and delta != 0:
                    continue
                for la in labels:
                    for lb in labels:
                        y = dict(x)
                        for k, q in enumerate(D): y[q] = la[k]; y[l + q] = lb[k]
                        on2 = tuple(y[p] for p in range(s + delta, e + delta)) in T
                        if on2 != on_d: return 'CONS'
    return 'ok'


def frames(d, r, lmax):
    mmin = max(1, (d - 1).bit_length())
    for l in range(2, (lmax or r) + 1):
        for m in range(mmin, l + 1):
            for rest in itertools.combinations(range(1, l), m - 1):
                D = (0,) + rest
                if l + max(D) + 1 > r: continue
                for c in itertools.product((0, 1), repeat=l - m):
                    for s in range(l + max(D) + 1 - r, 1):
                        yield l, D, c, s, s + r


if __name__ == '__main__':
    d, r = int(sys.argv[1]), int(sys.argv[2]); spacing = '--nospacing' not in sys.argv
    lmax = int(sys.argv[sys.argv.index('--lmax') + 1]) if '--lmax' in sys.argv else None
    nf = 0; na = 0; hits = []; stats = {}
    for l, D, c, s, e in frames(d, r, lmax):
        nf += 1
        if spacing and 2 * l > r: stats['spacing-impossible'] = stats.get('spacing-impossible', 0) + 1; continue
        for A in itertools.combinations(range(2 ** len(D)), d):
            na += 1
            W = words_of(l, D, c, A)
            res = check(l, D, W, s, e, spacing)
            stats[res] = stats.get(res, 0) + 1
            if res == 'ok': hits.append(dict(l=l, D=D, c=c, s=s, words=[''.join(map(str, w)) for w in W]))
    print(json.dumps(dict(d=d, r=r, spacing=spacing, frames=nf, alphabets=na, stats=stats, hits=len(hits), ex=hits[:3])), flush=True)
