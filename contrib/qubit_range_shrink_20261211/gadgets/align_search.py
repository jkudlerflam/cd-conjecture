"""ALIGN-only lower bound for gated classical block encodings ("split" designs).

Setting.  Legal strings = concatenations of words of a code W (length l, |W| = d) at one alignment.  The
off-diagonal (data) term of any exact classical block encoding must (matching-form bound) touch every varying
position of two abutting words, and it must vanish on every legal string at every misaligned window (otherwise
it maps legal strings out of the legal sector).  The weakest gate that fires on all aligned legal windows is
"the window content is a legal factor at phase phi"; ALIGN(W, s, e) says that no legal factor of length r = e - s
whose phase is that of the aligned window also has another phase.

For a window [s, e) (relative to the start of word 0) the varying positions D of W must satisfy
s <= min D and l + max D < e.  This script finds, for each d, the smallest r = e - s for which some code W and
window pass ALIGN.  This is a lower bound on the range of the DATA term of any split design in this family
(penalty/grammar terms may be separate), NOT on a full compiler.

usage: python3 align_search.py d lmin lmax rmax
"""
import itertools, sys, time, json
import numpy as np


def factor_sets(W, l, r):
    """sets of length-r factors (as ints) of bi-infinite concatenations of W, per phase p in [0, l)."""
    K = -(-(l - 1 + r) // l)
    W = np.array(W, dtype=np.int64)
    seq = np.zeros(1, dtype=np.int64)
    for _ in range(K):
        seq = (seq[:, None] << l | W[None, :]).ravel()
    tot = K * l; mask = (1 << r) - 1
    return [set(((seq >> (tot - p - r)) & mask).tolist()) for p in range(l)]


def align_ok(W, l, s, r):
    F = factor_sets(W, l, r)
    phi = s % l
    for q in range(l):
        if q != phi and F[phi] & F[q]:
            return False
    return True


def search(d, l, s, e):
    """codes W of size d, length l, varying only on V = positions q with s <= q and q + l < e; ALIGN(s, e)."""
    r = e - s
    V = [q for q in range(l) if q >= s and q + l < e]
    if 2 ** len(V) < d:
        return None
    fixedpos = [q for q in range(l) if q not in V]
    for fb in itertools.product((0, 1), repeat=len(fixedpos)):
        base = 0
        for q, b in zip(fixedpos, fb):
            base |= b << (l - 1 - q)
        cand = []
        for v in itertools.product((0, 1), repeat=len(V)):
            w = base
            for q, b in zip(V, v):
                w |= b << (l - 1 - q)
            cand.append(w)
        # backtracking with monotone pruning
        sol = []

        def bt(i, code):
            if len(code) == d:
                sol.append(list(code)); return True
            if len(cand) - i < d - len(code):
                return False
            for j in range(i, len(cand)):
                code.append(cand[j])
                if align_ok(code, l, s, r) and bt(j + 1, code):
                    return True
                code.pop()
            return False

        if bt(0, []):
            return sol[0]
    return None


if __name__ == '__main__':
    d, lmin, lmax, rmax = map(int, sys.argv[1:5])
    t0 = time.time(); best = None
    for r in range(2, rmax + 1):
        hits = []
        for l in range(lmin, lmax + 1):
            for s in range(-(l - 1), l):
                e = s + r
                W = search(d, l, s, e)
                if W:
                    hits.append(dict(r=r, l=l, s=s, W=[format(w, '0%db' % l) for w in W]))
        print(json.dumps(dict(d=d, r=r, hits=hits[:4], n=len(hits), t=round(time.time() - t0, 1))), flush=True)
        if hits:
            break
