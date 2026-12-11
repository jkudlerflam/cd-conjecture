"""Independent check of construction/ Lemmas 1-2 (doubling), written from the README text only.
Ring of N=3 cells, d_c=2 code states, two defect types (pin-like 'p', deep-like 'q'), 1 state each.
Build H = sum k_X (code) + sum D_i + sum Y1_X (annihilates P_X: needs a deep cell) + sum Ytilde_X
(within 1-Z_X, not commuting with single-cell Z_i) + sum O_X (Z_X off-diagonal).
Doubled Hamiltonian in the LOCAL form of the README:
   Ht = H_code (x) 1 + 1 (x) D_aux + sum_X [ -k_X (x) Q_X + L_X(b_X) (x) 1 ].
Checks: (1) Ht W = W H; (2) Tr e^{-bH} = Tr[P_W e^{-bHt}];
(3) Tr e^{-bHt} = sum_U (d_c-1)^{|U|} Tr[Pi^def_U e^{-b H^(U)}]  (H^(U): drop b_X touching U);
(4) Hoelder: |Tr[e^{-a0 Hc} A1 e^{-a1 Hc} A2 e^{-a2 Hc}]| <= ||A1|| ||A2|| Tr e^{-b Hc}.
Claude Opus 5.5 adversary subagent, 2026-12-11."""
import numpy as np, itertools, json
from scipy.linalg import expm
rng = np.random.default_rng(7)
N, dc = 3, 2
types = ['p', 'q']; dD = len(types); d = dc + dD; da = 1 + dD
def H_(m): a = rng.normal(size=(m, m)) + 1j*rng.normal(size=(m, m)); return (a + a.conj().T)/2
def kron(*ms):
    o = np.eye(1)
    for m in ms: o = np.kron(o, m)
    return o
def emb(op, X, dl, N=N):
    # X: tuple of cells (ring), op on ordered X; generic embedding via permutation
    nX = len(X); rest = [i for i in range(N) if i not in X]
    order = list(X) + rest
    full = np.kron(op, np.eye(dl ** len(rest)))
    # permute tensor legs from 'order' to natural
    T = full.reshape([dl]*N*2)
    perm = [order.index(i) for i in range(N)]
    T = T.transpose(perm + [N + p for p in perm])
    return T.reshape(dl**N, dl**N)
Zc = np.diag([1.]*dc + [0.]*dD); Pp = np.diag([0.]*dc + [1., 0.]); Pq = np.diag([0.]*dc + [0., 1.])
Pcell = Zc + Pp  # "P": no deep defect
def prodP(P, n): return kron(*[P]*n)
supports = [(0,), (1,), (2,), (0, 1), (1, 2), (2, 0)]
k, b = {}, {}
for X in supports:
    m = d**len(X); ZX = prodP(Zc, len(X)); PX = prodP(Pcell, len(X)); I = np.eye(m)
    k[X] = ZX @ H_(m) @ ZX * 0.3
    y1 = (I - PX) @ H_(m) @ (I - PX) * 0.2       # annihilates P_X both sides
    yt = (I - ZX) @ H_(m) @ (I - ZX) * 0.05      # within 1-Z_X
    o = ZX @ (rng.normal(size=(m, m))) @ (I - ZX) * 0.1
    b[X] = y1 + yt + o + o.conj().T
Dcell = np.diag([0.]*dc + [0.7, 1.3])
H = sum(emb(k[X], X, d) + emb(b[X], X, d) for X in supports) + sum(emb(Dcell, (i,), d) for i in range(N))
Hcode = sum(emb(k[X][:dc**len(X), :dc**len(X)] if False else None, X, dc) for X in []) if False else None
# code restriction: Z_X k Z_X restricted to code subspace of X
def code_block(M, n):
    idx = [sum(c[j]*d**(n-1-j) for j in range(n)) for c in itertools.product(range(dc), repeat=n)]
    return M[np.ix_(idx, idx)]
kc = {X: code_block(k[X], len(X)) for X in supports}
Hc = sum(emb(kc[X], X, dc) for X in supports)
# doubled space: cell = C (dc) x A (1+dD), A basis |0>=empty, then types
dk = dc*da
def cellop(cop, aop): return np.kron(cop, aop)
empty = np.zeros((da, da)); empty[0, 0] = 1
omega = np.zeros(dc); omega[0] = 1
Wc = np.zeros((dk, d))
for c in range(dc):
    v = np.zeros(dk); v[c*da + 0] = 1; Wc[:, c] = v
for t in range(dD):
    v = np.kron(omega, np.eye(da)[1+t]); Wc[:, dc+t] = v
W = kron(*[Wc]*N)
def Wn(n): return kron(*[Wc]*n)
Daux_cell = np.zeros((da, da)); Daux_cell[1:, 1:] = Dcell[dc:, dc:]
def QX(n): return np.eye(da**n) - kron(*[empty]*n)
def doubled_local(kcX, n):  # -k_X (x) Q_X arranged per cell (C x A per cell)
    # build on (C^n) x (A^n) then reorder to per-cell (C x A)^n
    M = np.kron(kcX, QX(n))
    T = M.reshape([dc]*n + [da]*n + [dc]*n + [da]*n)
    perm = []
    for j in range(n): perm += [j, n+j]
    perm2 = perm + [2*n + p for p in perm]
    return T.transpose(perm2).reshape(dk**n, dk**n)
def to_percell(Mc, Ma, n):
    M = np.kron(Mc, Ma); T = M.reshape([dc]*n + [da]*n + [dc]*n + [da]*n)
    perm = []
    for j in range(n): perm += [j, n+j]
    return T.transpose(perm + [2*n+p for p in perm]).reshape(dk**n, dk**n)
Ht = to_percell(Hc, np.eye(da**N), N) + sum(emb(np.kron(np.eye(dc), Daux_cell), (i,), dk) for i in range(N))
for X in supports:
    n = len(X)
    Ht += emb(-doubled_local(kc[X], n), X, dk)
    Ht += emb(Wn(n) @ b[X] @ Wn(n).conj().T, X, dk)
out = {}
out["1_HtW_minus_WH"] = float(np.abs(Ht @ W - W @ H).max())
beta = 1.7
ZH = np.trace(expm(-beta*H)).real
PW = W @ W.conj().T
out["2_TrH"] = ZH; out["2_TrPW_Ht"] = float(np.trace(PW @ expm(-beta*Ht)).real)
# (3) inclusion-exclusion
lhs = float(np.trace(expm(-beta*Ht)).real)
rhs = 0.0
Pdef = np.eye(d) - Zc
for r in range(N+1):
    for U in itertools.combinations(range(N), r):
        HU = sum(emb(k[X], X, d) for X in supports) + sum(emb(Dcell, (i,), d) for i in range(N)) \
             + sum(emb(b[X], X, d) for X in supports if not set(X) & set(U))
        PU = np.eye(d**N)
        for i in U: PU = PU @ emb(Pdef, (i,), d)
        rhs += (dc-1)**len(U) * np.trace(PU @ expm(-beta*HU)).real
out["3_TrHt"] = lhs; out["3_incl_excl"] = rhs
# (4) Hoelder on code with random non-Hermitian A's
A1 = rng.normal(size=Hc.shape) + 1j*rng.normal(size=Hc.shape); A2 = rng.normal(size=Hc.shape)
worst = 0
for a0, a1 in [(0.1, 0.2), (0.5, 0.5), (1.0, 0.1)]:
    a2 = beta - a0 - a1
    l = abs(np.trace(expm(-a0*Hc) @ A1 @ expm(-a1*Hc) @ A2 @ expm(-a2*Hc)))
    r = np.linalg.norm(A1, 2)*np.linalg.norm(A2, 2)*np.trace(expm(-beta*Hc)).real
    worst = max(worst, l/r)
out["4_hoelder_max_ratio"] = float(worst)
print(json.dumps(out, indent=1)); json.dump(out, open("doubling_check.json", "w"), indent=1)
