"""Audit of the SYNC upper-bound candidates (search_sync_9_10.log), independent code.
1. SYNC disjointness (aligned-phase window contents vs other phases).
2. C_inv on rings: H = sum_i T^i Q T^-i with Q = gate on aligned contents rewriting data of the two words;
   check H V_0 in V_0 and H|V_0 == parent ring (N words), by applying Q to every legal string.
3. Local recognizability at range r (needed for a range-r penalty whose kernel is the legal sector):
   number of cyclic strings of length L all of whose r-windows occur in legal strings, vs l*d^N.
4. Max density of aligned-gate windows on cyclic strings (if > 1/l, a gate-counting penalty K(L/l-#gates) fails).
"""
import itertools, sys
import numpy as np


def legal_windows(W, r):
    l = len(W[0]); d = len(W); nw = (r + l - 1) // l + 1
    ph = [set() for _ in range(l)]
    for seq in itertools.product(range(d), repeat=nw):
        s = [b for a in seq for b in W[a]]
        for q in range(l):
            ph[q].add(tuple(s[q:q + r]))
    return ph


def audit(Wstr, r, o, Ns=(3,), Lmax=40):
    W = [tuple(int(c) for c in w) for w in Wstr]; l = len(W[0]); d = len(W)
    ph = legal_windows(W, r); phi = (-o) % l
    others = set().union(*[ph[q] for q in range(l) if q != phi])
    print('W', Wstr, 'r', r, 'o', o, 'l', l, 'd', d)
    print(' 1. SYNC disjoint:', not (ph[phi] & others), ' #aligned', len(ph[phi]))
    D = [q for q in range(l) if len({w[q] for w in W}) > 1]
    # window starts at word_start - o: covers positions [-o, r-o) relative to word k start
    assert -o <= min(D) and l + max(D) < r - o, 'window does not cover both data regions'
    widx = {w: i for i, w in enumerate(W)}
    rng = np.random.default_rng(0)
    M = rng.normal(size=(d * d, d * d)) + 1j * rng.normal(size=(d * d, d * d)); h = (M + M.conj().T) / 2
    aligned = ph[phi]
    for N in Ns:
        L = N * l
        states = list(itertools.product(range(d), repeat=N)); sidx = {s: i for i, s in enumerate(states)}
        Hres = np.zeros((len(states), len(states)), complex); leak = 0.0
        for s in states:
            bits = [b for a in s for b in W[a]]
            out = {}
            for i in range(L):
                y = tuple(bits[(i + q) % L] for q in range(r))
                if y not in aligned: continue
                # decode a,b from the window: word k starts at i+o
                k = ((i + o) % L) // l
                assert (i + o) % l == 0
                a, b = s[k], s[(k + 1) % N]
                for a2 in range(d):
                    for b2 in range(d):
                        amp = h[a2 * d + b2, a * d + b]
                        if amp == 0: continue
                        nb = list(bits)
                        for q in range(l):
                            nb[(k * l + q) % L] = W[a2][q]; nb[((k + 1) * l + q) % L] = W[b2][q]
                        out[tuple(nb)] = out.get(tuple(nb), 0) + amp
            for tb, amp in out.items():
                tw = tuple(widx.get(tuple(tb[k * l:(k + 1) * l]), -1) for k in range(N))
                if -1 in tw: leak = max(leak, abs(amp))
                else: Hres[sidx[tw], sidx[s]] += amp
        # parent ring
        P = np.zeros_like(Hres)
        for s in states:
            for k in range(N):
                a, b = s[k], s[(k + 1) % N]
                for a2 in range(d):
                    for b2 in range(d):
                        t = list(s); t[k] = a2; t[(k + 1) % N] = b2
                        P[sidx[tuple(t)], sidx[s]] += h[a2 * d + b2, a * d + b]
        print(' 2. N=%d: leak=%.2e  max|H|V0 - P|=%.2e' % (N, leak, np.abs(Hres - P).max()))
    # 3. local recognizability: graph on (r-1)-bit states
    allw = set().union(*ph)
    n = 2 ** (r - 1); A = np.zeros((n, n), dtype=object)
    for w in allw:
        u = int(''.join(map(str, w[:-1])), 2); v = int(''.join(map(str, w[1:])), 2); A[u, v] += 1
    Af = A.astype(float)
    bad = []
    Ak = np.eye(n)
    for Lc in range(1, Lmax + 1):
        Ak = Ak @ Af
        tr = int(round(np.trace(Ak)))
        legal = l * d ** (Lc // l) if Lc % l == 0 else 0
        if tr != legal: bad.append((Lc, tr, legal))
    print(' 3. locally-legal cyclic strings != legal (L, #locally legal, #legal), first few:', bad[:6])
    # 4. max gate density via max mean cycle (Karp) on (r-1)-state graph with edge weight 1 if window aligned-gate
    #    edges = all 2^r windows (any string), weight = [window in aligned]
    INF = -1e9
    Dk = np.full((n + 1, n), INF); Dk[0, :] = 0
    src = []; dst = []; wt = []
    for x in range(2 ** r):
        u = x >> 1; v = x & (n - 1)
        y = tuple(int(c) for c in format(x, '0%db' % r))
        src.append(u); dst.append(v); wt.append(1.0 if y in aligned else 0.0)
    src = np.array(src); dst = np.array(dst); wt = np.array(wt)
    for k in range(1, n + 1):
        cand = Dk[k - 1, src] + wt
        row = np.full(n, INF); np.maximum.at(row, dst, cand); Dk[k] = row
    best = INF
    for v in range(n):
        if Dk[n, v] <= INF / 2: continue
        m = min((Dk[n, v] - Dk[k, v]) / (n - k) for k in range(n) if Dk[k, v] > INF / 2)
        best = max(best, m)
    print(' 4. max aligned-gate density on any string = %.4f  (1/l = %.4f)' % (best, 1 / l), flush=True)


if __name__ == '__main__':
    audit(['000001', '010001', '011001', '100001', '101001', '110001', '111001'], 9, 0, Ns=(3,))
    audit(['000001', '000101', '001101', '011001', '011101', '100001', '110001', '111001'], 10, 0, Ns=(3,))
    audit(['0000001', '0010001', '0100001', '0110001', '1000001', '1010001', '1100001', '1110001'], 10, 0, Ns=(2, 3))
