# Own code. Test: label-blind d=4 NN bonds that pass the README §1 "gauge-invariant" stoquastic test
# (every cycle has prod(-H_ij)>0, i.e. a diagonal sign gauge exists) on OBC, yet have AFM (Lieb-Mattis) label order.
import numpy as np, itertools, collections
from scipy.sparse import lil_matrix, csr_matrix
from scipy.sparse.linalg import eigsh
import scipy.sparse as sp

def bond_tJ(n, t=1.0, J=1.0, d=4):
    # site states: 0 = hole, 1..n = label (n <= d-1). label-blind: hop -t (no passing in 1D), exchange +J*(swap - 1) on two occupied sites
    h = np.zeros((d*d, d*d))
    idx = lambda a, b: a*d + b
    for a in range(1, n+1):
        h[idx(a,0), idx(0,a)] += -t; h[idx(0,a), idx(a,0)] += -t
        for b in range(1, n+1):
            if a != b:
                h[idx(b,a), idx(a,b)] += J      # in-place exchange, AFM sign (+)
            h[idx(a,b), idx(a,b)] += -J if a != b else 0.0  # -J n n  (so like pair: swap-1 = 0)
    return h

def bond_ULS(n=4, J=1.0):
    d = n; h = np.zeros((d*d, d*d))
    for a in range(d):
        for b in range(d):
            h[b*d+a, a*d+b] += J
    return h

def build(h, d, L, states):
    index = {s: i for i, s in enumerate(states)}
    H = lil_matrix((len(states), len(states)))
    hb = {(i, j): h[i, j] for i in range(d*d) for j in range(d*d) if abs(h[i, j]) > 1e-14}
    for k, s in enumerate(states):
        for j in range(L-1):
            col = s[j]*d + s[j+1]
            for (r, c), v in hb.items():
                if c != col: continue
                t = list(s); t[j], t[j+1] = divmod(r, d)
                H[index[tuple(t)], k] += v
    return csr_matrix(H)

def sign_free(H):
    # BFS gauge: exists s in {+-1}: s_i s_j H_ij <= 0 for all off-diagonal? (equivalent to cycle test for real H)
    H = H.tocoo(); n = H.shape[0]
    adj = collections.defaultdict(list)
    for i, j, v in zip(H.row, H.col, H.data):
        if i != j and abs(v) > 1e-12: adj[i].append((j, np.sign(v)))
    s = np.zeros(n, int); bad = 0
    for r in range(n):
        if s[r]: continue
        s[r] = 1; q = [r]
        while q:
            i = q.pop()
            for j, sg in adj[i]:
                want = -s[i]*int(sg)   # need s_i s_j sg <= 0
                if s[j] == 0: s[j] = want; q.append(j)
                elif s[j] != want: bad += 1
    return bad == 0, s

def onsite_gauge_ok(h, d):
    # translation-invariant on-site diagonal sign gauge on one bond? brute force over s in {+-1}^d
    best = None
    for s in itertools.product([1, -1], repeat=d):
        S = np.kron(np.diag(s), np.diag(s)); g = S @ h @ S
        off = g - np.diag(np.diag(g))
        if off.max() <= 1e-12: return True
    return False

def sectors(d, L, nlab, contents, holes):
    out = {}
    for cont in contents:
        st = [s for s in itertools.product(range(d), repeat=L)
              if all(s.count(l+1+holes*0 if holes else l) == cont[l] for l in range(nlab))
              and (sum(cont) == sum(1 for x in s if (x != 0 or not holes)))]
        out[cont] = st
    return out

def run(name, h, d, L, labels, contents):
    print(f"== {name}  L={L} OBC; on-site TI sign gauge makes bond stoquastic: {onsite_gauge_ok(h, d)}")
    for cont in contents:
        st = [s for s in itertools.product(range(d), repeat=L)
              if all(s.count(lab) == c for lab, c in zip(labels, cont)) and
              sum(1 for x in s if x in labels) == sum(cont)]
        H = build(h, d, L, st)
        ok, _ = sign_free(H)
        E = np.linalg.eigvalsh(H.toarray())[0] if H.shape[0] < 3000 else eigsh(H, k=1, which='SA')[1-1][0]
        print(f"  content {cont}: dim {len(st):5d}  cycle-test sign-free: {ok}   E0 = {E:.6f}")

if __name__ == "__main__":
    # SU(3) t-J at d=4 (states 0,1,2,3), label-blind, moving objects, AFM in-place exchange
    h = bond_tJ(3)
    assert np.allclose(h, h.T)
    run("SU(3) t-J, d=4, t=J=1, N=6 electrons", h, 4, 7, [1, 2, 3], [(6,0,0), (5,1,0), (4,1,1), (3,2,1), (2,2,2)])
    run("SU(3) t-J, d=4, t=J=1, N=3 electrons", h, 4, 6, [1, 2, 3], [(3,0,0), (2,1,0), (1,1,1)])
    # SU(4) ULS at d=4
    run("SU(4) ULS (swap, +J), d=4", bond_ULS(4), 4, 8, [0, 1, 2, 3], [(8,0,0,0), (5,1,1,1), (4,2,1,1), (2,2,2,2)])
    # SU(2) t-J (n=2) : on-site staggered gauge exists? check bond-level TI only
    run("SU(2) t-J, d=4 (state 3 unused)", bond_tJ(2), 4, 6, [1, 2], [(4,0), (3,1), (2,2)])
