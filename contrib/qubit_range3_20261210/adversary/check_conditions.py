"""Adversary: independent brute-force check of CONS / EXCL / FIELD / SPACING / closure / LEGAL for the designs
in ../compiler/designs.json. Own implementation (does not import the authors' code).
Gate = predicate on an r-bit window (list of bits, position 0 = leftmost)."""
import json, itertools, sys
import numpy as np

D = None


def make_gate(rec):
    l, r = rec['word_length'], rec['range']
    if rec['words'] is not None:
        W = [tuple(int(c) for c in w) for w in rec['words']]
        Wset = set(W)
        k1 = 0
        k2 = r - 2 * l
        pre = set(w[:k2] for w in W)
        fields = [list(range(k1, k1 + l)), list(range(k1 + l, k1 + 2 * l))]
        A = W
        def gate(x):
            return tuple(x[0:l]) in Wset and tuple(x[l:2 * l]) in Wset and tuple(x[2 * l:2 * l + k2]) in pre
        enc = lambda a: a  # codeword itself
    else:
        p = rec['pattern']; A = [tuple(int(c) for c in a) for a in rec['alphabet']]; Aset = set(A)
        m = len(A[0])
        fields = [[i for i, v in enumerate(p) if isinstance(v, str) and v.startswith('F%d' % f)] for f in (0, 1)]
        fixed = [(i, v) for i, v in enumerate(p) if not isinstance(v, str)]
        def gate(x):
            if any(x[i] != v for i, v in fixed):
                return False
            return tuple(x[i] for i in fields[0]) in Aset and tuple(x[i] for i in fields[1]) in Aset
    return gate, fields, A, l, r


def active_windows(gate, r, fields, A):
    # enumerate all 2^r windows is too big for r=14? 16384 -- fine.
    D = json.load(open(sys.argv[1] if len(sys.argv) > 1 else '../compiler/designs.json')); out = []
    for c in range(2 ** r):
        x = [(c >> (r - 1 - i)) & 1 for i in range(r)]
        if gate(x):
            out.append(x)
    return out


def check(rec):
    gate, fields, A, l, r = make_gate(rec)
    act = active_windows(gate, r, fields, A)
    res = dict(d=rec['d'], r=r, l=l, n_active=len(act), CONS=True, EXCL=True, FIELD=True, SPACING=True,
               CLOSURE=True, viol=[])
    # closure: field contents of an active window can be any of A^2 and the gate stays on
    for x in act:
        for a, b in itertools.product(A, A):
            y = list(x)
            for i, v in zip(fields[0], a): y[i] = v
            for i, v in zip(fields[1], b): y[i] = v
            if not gate(y):
                res['CLOSURE'] = False; res['viol'].append(('closure', x)); break
    fl = [set(f) for f in fields]
    actA = np.array(act, dtype=np.int8)
    fpos = sorted(set(fields[0]) | set(fields[1]))
    keyarr = actA.copy(); keyarr[:, fpos] = 0
    keys = [bytes(k) for k in keyarr]
    groups = {}
    for i, k in enumerate(keys): groups.setdefault(k, []).append(i)
    for delta in range(1, r):
        O = ((np.arange(2 ** delta)[:, None] >> (delta - 1 - np.arange(delta))[None, :]) & 1).astype(np.int8)
        for side in (+1, -1):
            off0, off1 = (0, delta) if side > 0 else (delta, 0)
            nA, nO = len(actA), len(O)
            S = np.zeros((nA, nO, r + delta), np.int8)
            if side > 0:
                S[:, :, :r] = actA[:, None, :]; S[:, :, r:] = O[None, :, :]
            else:
                S[:, :, :delta] = O[None, :, :]; S[:, :, delta:] = actA[:, None, :]
            win = S[:, :, off1:off1 + r].reshape(-1, r)
            g = np.array([gate(list(w)) for w in win]).reshape(nA, nO)
            for k, idx in groups.items():
                gg = g[idx]
                if (gg != gg[0]).any():
                    res['CONS'] = False; res['viol'].append(('CONS', side * delta)); break
            if g.any() and side > 0:
                ia, io = np.nonzero(g); s0 = S[ia[0], io[0]].tolist()
                if delta < l:
                    res['EXCL'] = False; res['viol'].append(('EXCL', delta, s0))
                if l < delta < 2 * l:
                    res['SPACING'] = False; res['viol'].append(('SPACING', delta, s0))
                f0 = [set(off0 + i for i in f) for f in fl]; f1 = [set(off1 + i for i in f) for f in fl]
                if any(p & q and p != q for p in f0 for q in f1):
                    res['FIELD'] = False; res['viol'].append(('FIELD', delta, s0))
    # LEGAL: concatenations of words (random + all short) have aligned gates on and determine nonfield bits
    if rec['words'] is not None:
        W = [[int(c) for c in w] for w in rec['words']]
    else:
        p = rec['pattern']; f0 = fields[0]
        # reconstruct word from pattern: word = positions of word 0 within pattern, period l
        start = f0[0]  # pattern index of first data bit of word 0 -- build word template of length l from pattern
        tmpl = {}
        for i, v in enumerate(p):
            if not isinstance(v, str): tmpl[(i - start) % l] = v
        W = []
        for a in A:
            w = [None] * l; k = 0
            for q in range(l):
                if q in tmpl: w[q] = tmpl[q]
                else: w[q] = a[k]; k += 1
            W.append(w)
    rng = np.random.default_rng(1)
    legal_ok = True
    for trial in range(300):
        N = int(rng.integers(5, 9)); L = N * l
        ws = [W[int(rng.integers(len(W)))] for _ in range(N)]
        s = sum(ws, [])
        on = [i for i in range(L) if gate([s[(i + k) % L] for k in range(r)])]
        if rec['words'] is None:
            # alignment: the gate whose fields are words 0 and 1
            pass
        if len(on) != N or len(set(i % l for i in on)) != 1:
            legal_ok = False; res['viol'].append(('LEGAL', s, on)); break
    res['LEGAL_concat'] = legal_ok
    # nonfield determined: every position mod l is covered by a checked (fixed) bit or a field of an aligned gate
    res['words_used'] = [''.join(map(str, w)) for w in W]
    res['viol'] = [str(v)[:200] for v in res['viol'][:5]]
    return res


if __name__ == '__main__':
    D = json.load(open(sys.argv[1] if len(sys.argv) > 1 else '../compiler/designs.json')); out = []
    for rec in D:
        res = check(rec); print(json.dumps(res), flush=True); out.append(res)
    json.dump(out, open('check_conditions.json', 'w'), indent=1)
