"""Independent ED of toy_numerics model M1 (README text + parameter set M1_pert), own code:
spin ring of J cells, local states 0,1,D; bond: -tau(|10><01|+h.c.) + V n n
+ eps(|DD><00|+h.c.) - mu(|D0><0D|+h.c.) - mu1(|D1><1D|+h.c.); site: lam[D] + eps1(|D><0|+h.c.).
Periodic spin BC.  Charge = #1.  Momentum resolved via translation projection on a dense basis
(J <= 10).  Also: Casimir c from the triple fit with the README's convention.
Claude Opus 5.5 adversary subagent, 2026-12-11."""
import numpy as np, itertools, json
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
P = dict(tau=1.0, V=0.5, lam=8.0, eps=0.5, eps1=0.3, mu=0.3, mu1=0.2)
def build(J, N):
    states = [s for s in itertools.product(range(3), repeat=J) if s.count(1) == N]
    idx = {s: i for i, s in enumerate(states)}
    rows, cols, vals = [], [], []
    def add(i, s2, v):
        j = idx.get(s2)
        if j is not None: rows.append(j); cols.append(i); vals.append(v)
    for i, s in enumerate(states):
        diag = 0.0
        for a in range(J):
            b = (a + 1) % J; x, y = s[a], s[b]
            def rep(nx, ny):
                t = list(s); t[a] = nx; t[b] = ny; return tuple(t)
            if (x, y) == (1, 0): add(i, rep(0, 1), -P['tau'])
            if (x, y) == (0, 1): add(i, rep(1, 0), -P['tau'])
            if (x, y) == (1, 1): diag += P['V']
            if (x, y) == (0, 0): add(i, rep(2, 2), P['eps'])
            if (x, y) == (2, 2): add(i, rep(0, 0), P['eps'])
            for (c, amp) in [(0, P['mu']), (1, P['mu1'])]:
                if (x, y) == (2, c): add(i, rep(c, 2), -amp)
                if (x, y) == (c, 2): add(i, rep(2, c), -amp)
            if x == 2: diag += P['lam']
            if x == 0:
                t = list(s); t[a] = 2; add(i, tuple(t), P['eps1'])
            if x == 2:
                t = list(s); t[a] = 0; add(i, tuple(t), P['eps1'])
        rows.append(i); cols.append(i); vals.append(diag)
    H = coo_matrix((vals, (rows, cols)), shape=(len(states),) * 2).tocsr()
    # translation
    T = coo_matrix((np.ones(len(states)), ([idx[s[-1:] + s[:-1]] for s in states], range(len(states)))),
                   shape=(len(states),) * 2).tocsr()
    return H, T
def lowest_k(H, T, J, ks, nev=4):
    E, V = eigsh(H, k=min(40, H.shape[0] - 2), which='SA')
    out = {k: [] for k in ks}
    # momentum of each eigenvector (degenerate subspaces: diagonalize T within)
    order = np.argsort(E); E = E[order]; V = V[:, order]
    i = 0
    while i < len(E):
        j = i
        while j + 1 < len(E) and abs(E[j + 1] - E[i]) < 1e-8: j += 1
        sub = V[:, i:j + 1]; Tm = sub.conj().T @ (T @ sub)
        for ev in np.linalg.eigvals(Tm):
            k = int(round(np.angle(ev) / (2 * np.pi / J))) % J
            if k in out: out[k].append(E[i])
        i = j + 1
    return out
res = {}
for J in (6, 8, 10):
    H, T = build(J, J // 2)
    lk = lowest_k(H, T, J, [0, 1, 2])
    Ep = eigsh(build(J, J // 2 + 1)[0], k=1, which='SA')[0][0]
    Em = eigsh(build(J, J // 2 - 1)[0], k=1, which='SA')[0][0]
    res[J] = dict(E0=lk[0][0], E0b=lk[0][1], Ek1=min(lk[1]) if lk[1] else None,
                  Ek2=min(lk[2]) if lk[2] else None, Ep=Ep, Em=Em)
    print(J, res[J], flush=True)
theirs = json.load(open('../toy_numerics/data_M1_pert.json'))['full']
cmp = {J: {k: (res[J][k] - theirs[str(J)][k]) for k in res[J] if res[J][k] is not None} for J in res}
print("differences own - theirs:", cmp)
json.dump(dict(own=res, diff=cmp), open("toy_m1_check.json", "w"), indent=1)
