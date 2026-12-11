"""T1 check: letter-conserving NN caterpillar dynamics (adjacent transpositions xy<->yx, (x,y) in I) on
alphabet {0} + S', S' = {a,b,c} (d = 4). Mobile letters commute with 0 (else immobile), so the Krylov
invariant of a configuration is (#0, trace of its S'-projection).
(i)  verify by BFS that move-graph components == projection-lemma classes (all words up to length 7);
(ii) for every independence relation I on S', find the largest set W of label traces (length <= LMAX) that
     pairwise commute (pass) and are protected at finite density (multiset of labels determined by the
     invariant <=> projection-length vectors linearly independent).  Theorem: |W| <= number of dependent pairs
     (incl. diagonal) <= 6; Duboc's theorem gives <= |S'| = 3.
Usage: python t1_traces.py [LMAX]   (~1 min for LMAX = 5)"""
import itertools, sys, json
import numpy as np

S = 'abc'
LMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 5
PAIRS = [('a', 'b'), ('a', 'c'), ('b', 'c')]


def dep_pairs(I):
    return [(x, x) for x in S] + [p for p in PAIRS if p not in I]


def sig(w, I):
    """projection-lemma signature: projections onto each dependent pair (incl. single letters)."""
    return tuple(''.join(ch for ch in w if ch in p) for p in dep_pairs(I))


def bfs_class(w, I):
    Iful = set(I) | {(y, x) for (x, y) in I}
    seen = {w}; st = [w]
    while st:
        u = st.pop()
        for i in range(len(u) - 1):
            if (u[i], u[i + 1]) in Iful:
                v = u[:i] + u[i + 1] + u[i] + u[i + 2:]
                if v not in seen:
                    seen.add(v); st.append(v)
    return frozenset(seen)


def check_projection_lemma(I, L=7):
    words = [''.join(t) for n in range(1, L + 1) for t in itertools.product(S, repeat=n)]
    # group by signature, compare with BFS classes
    bysig = {}
    for w in words:
        bysig.setdefault(sig(w, I), set()).add(w)
    for k, cls in bysig.items():
        w = next(iter(cls))
        if bfs_class(w, I) != frozenset(cls):
            return False
    return True


def max_protected_passing(I):
    traces = {}
    for n in range(1, LMAX + 1):
        for t in itertools.product(S, repeat=n):
            w = ''.join(t); s = sig(w, I)
            traces.setdefault(s, w)
    T = list(traces.items())
    vec = [np.array([len(p) for p in s], float) for s, w in T]
    # commuting graph
    N = len(T)
    comm = np.zeros((N, N), bool)
    for i in range(N):
        for j in range(i, N):
            wi, wj = T[i][1], T[j][1]
            c = sig(wi + wj, I) == sig(wj + wi, I)
            comm[i, j] = comm[j, i] = c
    best = (0, [])

    def rec(chosen, cand):
        nonlocal best
        if len(chosen) > best[0]:
            best = (len(chosen), [T[i][1] for i in chosen])
        for k, j in enumerate(cand):
            M = np.array([vec[i] for i in chosen + [j]])
            if np.linalg.matrix_rank(M) == len(chosen) + 1:
                newc = [x for x in cand[k + 1:] if comm[j, x]]
                if len(chosen) + 1 + min(len(newc), 6) > best[0]:
                    rec(chosen + [j], newc)
    rec([], list(range(N)))
    return best, N


out = []
for r in range(4):
    for I in itertools.combinations(PAIRS, r):
        ok = check_projection_lemma(I)
        (m, W), N = max_protected_passing(I)
        D = len(dep_pairs(I))
        print(f"I={I}: projection lemma BFS check {ok}; #traces<={LMAX}: {N}; dep pairs {D}; "
              f"max protected passing set {m}: {W}", flush=True)
        out.append(dict(I=I, lemma_ok=ok, ntraces=N, dep=D, max=m, W=W))
json.dump(out, open(f'data_t1_L{LMAX}.json', 'w'), indent=1)
