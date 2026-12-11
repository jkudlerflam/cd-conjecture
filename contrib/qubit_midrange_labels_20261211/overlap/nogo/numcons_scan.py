"""Exhaustive / sampled scan of particle-number-conserving product-basis move graphs on a
one-qubit-translation-invariant qubit chain of range R (open chain).

A model = a set of allowed off-diagonal moves p <-> q between R-bit window patterns of equal
weight, applied at every window position (any nonzero amplitudes, any signs: Krylov
connectivity only).  For each model we ask for a set W of word labels (binary words that start
and end with 1 and contain no run of R-1 zeros) such that, pairwise (including u=u):
  mobile    : 0^G u 0^M  ~  0^M u 0^G          (isolated object translates)
  passing   : 0^G u 0^G v 0^G  ~  0^G v 0^G u 0^G
  protected : every configuration in the Krylov component of 0^G u 0^G v 0^G that parses as
              objects separated by >= R-1 zeros parses as the multiset {u, v}
(G = R-1 zeros: no window touches two separated objects).  We report the largest such W
(a clique search).  T1 (qubit form) predicts |W| <= 1 for letter-conserving moves.
Usage: python numcons_scan.py R [maxlen] [nsample(0=all)] [cons|all] [p_edge]
"""
import sys, itertools, json, time, random
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

R = int(sys.argv[1]) if len(sys.argv) > 1 else 3
MAXLEN = int(sys.argv[2]) if len(sys.argv) > 2 else 4
NSAMP = int(sys.argv[3]) if len(sys.argv) > 3 else 0
CONS = (sys.argv[4] != 'all') if len(sys.argv) > 4 else True   # 'all': drop number conservation
PEDGE = float(sys.argv[5]) if len(sys.argv) > 5 else 0.5        # edge probability when sampling
G = R - 1

def bits(x, L):
    return ''.join('1' if (x >> (L - 1 - i)) & 1 else '0' for i in range(L))

# all equal-weight pattern pairs
pats = list(range(2 ** R))
edges = [(p, q) for p in pats for q in pats if p < q and (not CONS or bin(p).count('1') == bin(q).count('1'))]

words = []
for l in range(1, MAXLEN + 1):
    for x in range(2 ** l):
        w = bits(x, l)
        if w[0] == '1' and w[-1] == '1' and '0' * G not in w:
            words.append(w)

def parse(s):
    """split by runs of >= G zeros; return sorted tuple of objects"""
    objs, cur, z = [], '', 0
    for ch in s:
        if ch == '1':
            if cur and z >= G:
                objs.append(cur.rstrip('0')); cur = ''
            cur += ch; z = 0
        else:
            if cur:
                cur += ch
            z += 1
    if cur:
        objs.append(cur.rstrip('0'))
    return tuple(sorted(objs))

cache = {}
def components(model, L, N):
    key = (model, L, N)
    if key in cache:
        return cache[key]
    states = np.array([x for x in range(2 ** L) if (not CONS) or bin(x).count('1') == N], dtype=np.int64)
    idx = {int(x): i for i, x in enumerate(states)}
    rows, cols = [], []
    mask = 2 ** R - 1
    for e in model:
        p, q = edges[e]
        for pos in range(L - R + 1):
            sh = L - R - pos
            win = (states >> sh) & mask
            for a, b in ((p, q), (q, p)):
                sel = np.nonzero(win == a)[0]
                if len(sel):
                    new = states[sel] ^ ((a ^ b) << sh)
                    rows.extend(sel.tolist()); cols.extend(idx[int(y)] for y in new)
    n = len(states)
    A = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    nc, lab = connected_components(A, directed=False)
    cache[key] = (states, idx, lab)
    return cache[key]

def comp_of(model, s):
    L, N = len(s), s.count('1')
    states, idx, lab = components(model, L, N)
    return states, idx, lab, idx[int(s, 2)]

def same(model, s, t):
    states, idx, lab, i = comp_of(model, s)
    return lab[idx[int(t, 2)]] == lab[i]

def protected(model, s, content):
    states, idx, lab, i = comp_of(model, s)
    L = len(s)
    for x in states[lab == lab[i]]:
        if parse(bits(int(x), L)) not in (content,):
            p = parse(bits(int(x), L))
            # only configurations that parse into >=2 separated objects are checked
            if len(p) >= 2:
                return False
    return True

def analyse(model):
    z = '0' * G
    mob = [u for u in words if same(model, z + u + z + '0', z + '0' + u + z)]
    good = {}
    for i, u in enumerate(mob):
        for v in mob[i:]:
            s = z + u + z + v + z
            t = z + v + z + u + z
            ok = same(model, s, t) if u != v else True
            ok = ok and protected(model, s, tuple(sorted((u, v))))
            good[(u, v)] = good[(v, u)] = ok
    # largest W: all pairs (incl. self) good
    cand = [u for u in mob if good[(u, u)]]
    best = []
    for r in range(len(cand), 0, -1):
        for W in itertools.combinations(cand, r):
            if all(good[(a, b)] for a, b in itertools.combinations(W, 2)):
                best = list(W); break
        if best:
            break
    return len(mob), best

def main():
    t0 = time.time()
    E = len(edges)
    if NSAMP:
        rng = random.Random(1)
        models = [tuple(e for e in range(E) if rng.random() < PEDGE) for _ in range(NSAMP)]
    else:
        models = [tuple(e for e in range(E) if m >> e & 1) for m in range(2 ** E)]
    hist, examples = {}, {}
    for m in models:
        cache.clear()
        nm, best = analyse(m)
        k = len(best)
        hist[k] = hist.get(k, 0) + 1
        if k >= 2 and len(examples) < 20:
            examples[str([(bits(edges[e][0], R), bits(edges[e][1], R)) for e in m])] = best
    out = dict(R=R, number_conserving=CONS, p_edge=PEDGE if NSAMP else None, maxlen=MAXLEN, nmodels=len(models), n_edges=E, words=words,
               hist_maxW=hist, examples_W_ge2=examples, runtime_s=round(time.time() - t0, 1))
    print(json.dumps(out, indent=1))

if __name__ == '__main__':
    main()
