"""verify4.py — triple-level exact Krylov test for search hits (labels of any length), OBC and PBC.
For a structure rep[16] (generic amplitudes inside each class of two-site configurations) and a label set S
(strings over 0..3), BFS the product-basis move graph from every seed  u_1 u_2 ... u_k 0^(L - sum|u|)
(all multisets of <= kmax labels, every ordering) and report
  merged:      components containing seeds of different label contents (content not protected),
  not-passing: contents whose orderings fall into different components.
Claude Opus 5.5 for Sal Pace, 2026-12-11.  Independent of monoid_search*.py (plain BFS, no union-find)."""
import itertools, json, sys
from collections import deque


def moves_of(rep):
    cls = {}
    for p, r in enumerate(rep):
        cls.setdefault(r, []).append(p)
    nb = {p: [q for q in cls[rep[p]] if q != p] for p in range(16)}
    return nb


def bfs(seed, nb, L, pbc, cap):
    seen = {seed}; dq = deque([seed])
    bonds = [(i, i + 1) for i in range(L - 1)] + ([(L - 1, 0)] if pbc else [])
    while dq:
        s = dq.popleft()
        for i, j in bonds:
            p = 4 * s[i] + s[j]
            for q in nb[p]:
                t = list(s); t[i], t[j] = q // 4, q % 4; t = tuple(t)
                if t not in seen:
                    seen.add(t); dq.append(t)
                    if len(seen) > cap:
                        return None
    return seen


def verify(rep, S, Ls, kmax=3, cap=2_000_000):
    nb = moves_of(rep)
    out = []
    for pbc in (False, True):
        for L in Ls:
            comp = {}; ncomp = 0; content_of = {}; comps_of = {}
            for k in range(kmax + 1):
                for ms in itertools.combinations_with_replacement(range(len(S)), k):
                    if sum(len(S[i]) for i in ms) > L:
                        continue
                    for order in set(itertools.permutations(ms)):
                        w = ''.join(S[i] for i in order)
                        seed = tuple(int(c) for c in w + '0' * (L - len(w)))
                        if seed not in comp:
                            cc = bfs(seed, nb, L, pbc, cap)
                            if cc is None:
                                out.append({'L': L, 'pbc': pbc, 'error': 'cap', 'seed': w}); continue
                            for s in cc:
                                comp[s] = ncomp
                            ncomp += 1
                        c = comp[seed]
                        content_of.setdefault(c, set()).add(ms)
                        comps_of.setdefault(ms, set()).add(c)
            merged = [sorted(v) for v in content_of.values() if len(v) > 1]
            notpass = [m for m, v in comps_of.items() if len(v) > 1]
            out.append({'L': L, 'pbc': pbc, 'contents': len(comps_of), 'merged': merged, 'not_passing': notpass})
    return out


if __name__ == '__main__':
    rep = json.loads(sys.argv[1]); S = sys.argv[2].split(',')
    Ls = [int(x) for x in sys.argv[3].split(',')]
    for r in verify(rep, S, Ls):
        print(r)
