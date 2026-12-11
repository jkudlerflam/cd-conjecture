"""verify_uf.py — triple-level exact Krylov test by full union-find on all 4^L product states, OBC and PBC
(numba; L <= 13).  Same criterion as verify4.py (BFS) but fast.  For a structure rep[16] and label strings S:
every multiset of <= kmax labels, every ordering, seed = concatenation + 0-padding; report merged contents and
non-passing contents.  Also reports the abelian rank test: rank of the label content vectors in Z^4 / Lambda
(Lambda spanned by e_a+e_b-e_c-e_d over relations ab ~ cd) after quotienting the vacuum direction e_0.
Claude Opus 5.5 for Sal Pace, 2026-12-11."""
import os, sys, json, itertools
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
import numba as nb
from monoid_search import _find


@nb.njit(cache=True)
def classes_bc(rep, L, pbc):
    N = 4 ** L
    par = np.arange(N, dtype=np.int64)
    nbond = L if pbc else L - 1
    for x in range(N):
        for i in range(nbond):
            if i < L - 1:
                sh = 4 ** (L - 2 - i)
                p = (x // sh) % 16
                q = rep[p]
                if q != p:
                    y = x + (q - p) * sh
                else:
                    continue
            else:  # wrap bond: site L-1 (lowest digit) with site 0 (highest digit)
                a = x // 4 ** (L - 1); b = x % 4
                p = 4 * b + a  # ordered (site L-1, site 0)
                q = rep[p]
                if q == p:
                    continue
                na = q % 4; nb_ = q // 4
                y = x + (na - a) * 4 ** (L - 1) + (nb_ - b)
            ra = _find(par, x); rb = _find(par, y)
            if ra != rb:
                if ra < rb:
                    par[rb] = ra
                else:
                    par[ra] = rb
    return par


def abelian_rank(rep, S):
    rel = []
    for p in range(16):
        q = rep[p]
        if q != p:
            v = np.zeros(4); v[p // 4] += 1; v[p % 4] += 1; v[q // 4] -= 1; v[q % 4] -= 1; rel.append(v)
    e0 = np.zeros(4); e0[0] = 1
    base = np.array(rel + [e0]) if rel else e0[None]
    r0 = np.linalg.matrix_rank(base)
    vecs = []
    for w in S:
        v = np.zeros(4)
        for c in w: v[int(c)] += 1
        vecs.append(v)
    return int(np.linalg.matrix_rank(np.vstack([base] + [np.array(vecs)])) - r0)


def verify(rep, S, Ls, kmax=3):
    rep = np.array(rep, np.int64)
    out = []
    for pbc in (False, True):
        for L in Ls:
            R = classes_bc(rep, L, pbc)
            content_of = {}; comps_of = {}
            for k in range(kmax + 1):
                for ms in itertools.combinations_with_replacement(range(len(S)), k):
                    if sum(len(S[i]) for i in ms) > L:
                        continue
                    for order in set(itertools.permutations(ms)):
                        w = ''.join(S[i] for i in order)
                        x = int(w + '0' * (L - len(w)), 4)
                        c = int(R[x])
                        content_of.setdefault(c, set()).add(ms); comps_of.setdefault(ms, set()).add(c)
            merged = [sorted(v) for v in content_of.values() if len(v) > 1]
            notpass = [m for m, v in comps_of.items() if len(v) > 1]
            out.append({'L': L, 'pbc': pbc, 'contents': len(comps_of), 'merged': merged, 'not_passing': notpass})
            del R
    return out


if __name__ == '__main__':
    rep = json.loads(sys.argv[1]); S = sys.argv[2].split(',')
    Ls = [int(x) for x in sys.argv[3].split(',')]
    print('abelian rank of labels (vacuum quotiented):', abelian_rank(rep, S))
    for r in verify(rep, S, Ls):
        print(r)
