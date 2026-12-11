"""Numerical check of the doubling identity of construction/README.md, Lemma 1.

Random instance on an open chain of N cells, H_i = C_i (+) D_i.
H = sum_X khat_X + sum_i D_i + sum_X v_X + sum_X o_X with
  khat_X = Z_X khat_X Z_X, D_i >= Delta on D_i, v_X = (1-Z_X) v_X (1-Z_X)
  (NOT commuting with the single-cell Z_i: dynamic defects), o_X off-diagonal.
K_i = C_i (x) A_i, A_i = C|0> (+) D_i, W_i: c -> c(x)|0>, d -> omega(x)d.
Checks (all exact identities):
 (a) Kt W = W H, where Kt = sum_sigma (H_code - Hbd_S(sigma)) (x) Pi^aux_sigma
     + 1 (x) D_aux + sum_X L_X(b_X) (x) 1   (b = v + o, local lifts only);
 (b) Tr_H e^{-beta H} = Tr_K[P_W e^{-beta Kt}];
 (c) the sector propagator identity Et_sigma W = W E_sigma.
Usage: python3 lift_check.py   (numpy, scipy; < 10 s)
"""
import itertools, json, sys
import numpy as np
from scipy.linalg import expm

rng = np.random.default_rng(1)
N, dc, dd = 3, 2, 2
d = dc + dd
da = 1 + dd

def herm(m):
    a = rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m))
    return (a + a.conj().T) / 2

def kron(*ms):
    out = np.eye(1)
    for m in ms:
        out = np.kron(out, m)
    return out

def embed(op, X, dims):
    """op acting on consecutive cells X (list) of a chain with local dims."""
    left = int(np.prod(dims[:X[0]])) if X[0] > 0 else 1
    right = int(np.prod(dims[X[-1] + 1:])) if X[-1] + 1 < len(dims) else 1
    return kron(np.eye(left), op, np.eye(right))

# single-cell projectors on H_i
Zc = np.diag([1.0] * dc + [0.0] * dd)
Dp = np.eye(d) - Zc
def ZX(X):
    return kron(*[Zc] * len(X))

supports = [[0], [1], [2], [0, 1], [1, 2], [0, 1, 2]]
dimsH = [d] * N
H_code_terms, V_terms, O_terms = [], [], []
for X in supports:
    m = d ** len(X)
    Z = ZX(X)
    k = Z @ herm(m) @ Z * 0.3
    v = (np.eye(m) - Z) @ herm(m) @ (np.eye(m) - Z) * 0.2
    o0 = Z @ rng.normal(size=(m, m)) @ (np.eye(m) - Z) * 0.1
    H_code_terms.append((X, k)); V_terms.append((X, v)); O_terms.append((X, o0 + o0.conj().T))
Dloc = []
for i in range(N):
    g = herm(dd); g = g - np.linalg.eigvalsh(g)[0] * np.eye(dd) + 1.0  # >= 1 on D_i
    Dfull = np.zeros((d, d), complex); Dfull[dc:, dc:] = g
    Dloc.append(Dfull)

H = sum(embed(k, X, dimsH) for X, k in H_code_terms)
H += sum(embed(Dloc[i], [i], dimsH) for i in range(N))
H += sum(embed(v, X, dimsH) for X, v in V_terms)
H += sum(embed(o, X, dimsH) for X, o in O_terms)

# doubled space: per cell C_i (x) A_i, ordering (code, aux) inside each cell
dk = dc * da
dimsK = [dk] * N
omega = np.zeros(dc); omega[0] = 1.0
Wc = np.zeros((dk, d))
for c in range(dc):
    e = np.zeros(dc); e[c] = 1; a = np.zeros(da); a[0] = 1
    Wc[:, c] = np.kron(e, a)
for j in range(dd):
    a = np.zeros(da); a[1 + j] = 1
    Wc[:, dc + j] = np.kron(omega, a)
def WX(n):
    return kron(*[Wc] * n)
W = WX(N)

# code-only operators on K: act on code factor of each cell, identity on aux
def code_on_K(opc, X):
    # opc acts on (C)^{|X|}; reorder into cells (code,aux)
    n = len(X)
    big = np.kron(opc, np.eye(da ** n))       # (C^n) (x) (A^n)
    # permutation from (c1..cn,a1..an) to (c1 a1 .. cn an)
    perm = list(itertools.chain(*[(i, n + i) for i in range(n)]))
    dims = [dc] * n + [da] * n
    T = big.reshape(dims * 2)
    T = T.transpose(perm + [2 * n + p for p in perm])
    return embed(T.reshape(dk ** n, dk ** n), X, dimsK)
def aux_on_K(opa, i):
    return embed(np.kron(np.eye(dc), opa), [i], dimsK)

# code Hamiltonian terms as code operators (restrict khat to C_X)
def restrict_code(k, X):
    idx = [sum(cs[t] * d ** (len(X) - 1 - t) for t in range(len(X)))
           for cs in itertools.product(range(dc), repeat=len(X))]
    return k[np.ix_(idx, idx)]
code_terms = [(X, restrict_code(k, X)) for X, k in H_code_terms]

aux_def = np.diag([0.0] + [1.0] * dd)  # aux projector onto defect
aux_emp = np.diag([1.0] + [0.0] * dd)
Daux = []
for i in range(N):
    g = np.zeros((da, da), complex); g[1:, 1:] = Dloc[i][dc:, dc:]
    Daux.append(g)

Kt = sum(aux_on_K(Daux[i], i) for i in range(N))
for sigma in itertools.product([0, 1], repeat=N):  # 1 = defect
    S = {i for i in range(N) if sigma[i]}
    Pi = kron(*[aux_def if s else aux_emp for s in sigma])
    PiK = np.eye(dk ** N)
    for i, s in enumerate(sigma):
        PiK = PiK @ aux_on_K(aux_def if s else aux_emp, i)
    Hc_out = sum((code_on_K(k, X) for X, k in code_terms if not (set(X) & S)), np.zeros((dk ** N, dk ** N), complex))
    Kt += Hc_out @ PiK   # = (H_code - Hbd_S) (x) Pi_sigma ; commute since disjoint factors
for X, b in V_terms + O_terms:
    Kt += embed(WX(len(X)) @ b @ WX(len(X)).conj().T, X, dimsK)

res = {}
res["a_KtW_minus_WH"] = float(np.abs(Kt @ W - W @ H).max())
beta = 2.0
PW = W @ W.conj().T
lhs = np.trace(expm(-beta * H)).real
rhs = np.trace(PW @ expm(-beta * Kt)).real
res["b_trace_H"] = lhs; res["b_trace_K_PW"] = rhs; res["b_rel_err"] = abs(lhs - rhs) / lhs
# (c) sector propagator: H_ref = H_code^{S^c} + D on sector sigma
u = 0.7
errc = 0.0
Href = sum(embed(k, X, dimsH) for X, k in H_code_terms) + sum(embed(Dloc[i], [i], dimsH) for i in range(N))
Kref = Kt - sum(embed(WX(len(X)) @ b @ WX(len(X)).conj().T, X, dimsK) for X, b in V_terms + O_terms)
for sigma in itertools.product([0, 1], repeat=N):
    PiH = kron(*[Dp if s else Zc for s in sigma])
    PiK = np.eye(dk ** N)
    for i, s in enumerate(sigma):
        PiK = PiK @ aux_on_K(aux_def if s else aux_emp, i)
    E = expm(-u * Href) @ PiH
    Et = expm(-u * Kref) @ PiK
    errc = max(errc, float(np.abs(Et @ W - W @ E).max()))
    res["c_Href_commutes_Pi"] = float(np.abs(Href @ PiH - PiH @ Href).max())
res["c_EtW_minus_WE"] = errc
# dynamic check: V does not commute with single-cell Z_i
res["V_Zi_commutator"] = float(np.abs(sum(embed(v, X, dimsH) for X, v in V_terms) @ embed(Zc, [1], dimsH)
                                       - embed(Zc, [1], dimsH) @ sum(embed(v, X, dimsH) for X, v in V_terms)).max())
print(json.dumps(res, indent=1))

# (d) dropping P_W: Tr_K e^{-beta Kt} = sum_U (dc-1)^{|U|} Tr_H[Pi^def_U e^{-beta H^(U)}],
#     H^(U) = H without the v_X, o_X touching U (U = untouched winding defect cells).
lhs_d = np.trace(expm(-beta * Kt)).real
rhs_d = 0.0
for U in itertools.chain.from_iterable(itertools.combinations(range(N), r) for r in range(N + 1)):
    HU = sum(embed(k, X, dimsH) for X, k in H_code_terms) + sum(embed(Dloc[i], [i], dimsH) for i in range(N))
    HU = HU + sum((embed(b, X, dimsH) for X, b in V_terms + O_terms if not (set(X) & set(U))),
                  np.zeros_like(HU))
    PU = np.eye(d ** N)
    for i in U:
        PU = PU @ embed(Dp, [i], dimsH)
    rhs_d += (dc - 1) ** len(U) * np.trace(PU @ expm(-beta * HU)).real
res["d_trace_K_noPW"] = lhs_d; res["d_inclusion_exclusion"] = rhs_d
res["d_rel_err"] = abs(lhs_d - rhs_d) / lhs_d
print(json.dumps(res, indent=1))
json.dump(res, open("lift_check.json", "w"), indent=1)
