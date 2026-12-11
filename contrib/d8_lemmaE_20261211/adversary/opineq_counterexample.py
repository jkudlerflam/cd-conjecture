"""Attack (a): operator inequalities do not give semigroup / trace-product bounds.

A >= B (even A = B + c*N + R with R >= 0, [B,N]=0) does NOT imply
  (1) ||e^{-sA} x|| <= ||e^{-sB} x||,
  (2) Tr[C e^{-sA}] <= Tr[C e^{-sB}] for C >= 0,
  (3) Tr[e^{-aA} X e^{-bA} X^*] <= Tr[e^{-aB} X e^{-bB} X^*].
Only Tr f(A) <= Tr f(B) for f decreasing (Weyl) and block bounds
||P e^{-sA} P|| <= e^{-s inf sigma(PAP)} for A-invariant P survive.

Part 1: 2x2 example.  Part 2: a Lemma-D-shaped toy: code = 3-site XX ring
segment (free hopping tau), one extra 'defect' site.  B = compressed code + (lam/2) N_def
(the D* lift), A = B + R, R >= 0 couples defect to code non-commutingly.
We check A >= B and exhibit violations of the 'relative decay' heuristic
  <psi| P_def e^{-sA} P_def |psi>  <=  e^{-lam s/2} <psi| e^{-s D*(Hcode)} |psi>.
Claude Opus 5.5 adversary subagent, 2026-12-11.
"""
import numpy as np, json
from scipy.linalg import expm, eigh
rng = np.random.default_rng(1)
out = {}
# Part 1
B = np.diag([0.0, 10.0])
u = np.array([1.0, -1.0]) / np.sqrt(2)
A = B + 10 * np.outer(u, u)
assert eigh(A - B, eigvals_only=True).min() >= -1e-12
e2 = np.array([0.0, 1.0])
p1 = []
for s in [0.5, 1, 2, 4]:
    nA = np.linalg.norm(expm(-s * A) @ e2); nB = np.linalg.norm(expm(-s * B) @ e2)
    p1.append(dict(s=s, normA=nA, normB=nB, ratio=nA / nB))
out["2x2"] = dict(A=A.tolist(), B=B.tolist(), note="A-B = 10|u><u| >= 0; vector e2", rows=p1)

# Part 2: code-like toy.  Hilbert space = (code spins on sites 0..L-1) x (defect flag on site d).
# Code: hard-core bosons/XX with hopping tau on L=4 open chain, site d=1 may host a defect.
# Defect sector: site d is replaced by defect state |D>; code on other sites.
# We work in the 'single site has local dim 3' picture: |0>,|1> code, |D> defect.
L, d, tau, lam = 4, 1, 1.0, 0.6
loc = 3
def op(single, site):
    mats = [np.eye(loc)] * L
    mats = list(mats); mats[site] = single
    M = mats[0]
    for m in mats[1:]:
        M = np.kron(M, m)
    return M
sp = np.zeros((3, 3)); sp[1, 0] = 1.0  # b^dagger on code levels
Zl = np.diag([1.0, 1.0, 0.0])           # code projector
Pd = np.diag([0.0, 0.0, 1.0])           # defect projector
H_code_terms = []
for i in range(L - 1):
    h = tau * (op(sp, i) @ op(sp.T, i + 1) + op(sp.T, i) @ op(sp, i + 1))
    H_code_terms.append((i, h))
dim = loc ** L
Zall = np.eye(dim)
for i in range(L):
    Zall = Zall @ op(Zl, i)
# D* lift: on defect sites replace by <Omega|.|Omega> with Omega=|0>; compressed hopping across
# a defect site vanishes (the hopping term has zero vacuum expectation on that site).
def Dstar(term_sites, h):
    # h already acts as zero when a site is |D> because sp has no |D> components -> compression
    return h
H_D = sum(Dstar(None, h) for _, h in H_code_terms)
Ndef = sum(op(Pd, i) for i in range(L))
Bm = H_D + (lam / 2) * Ndef
# R >= 0: a defect at d that "pulls" the code: R = g * W^dag W with W = (defect at d) x (b on d+1) - c * (b^dag on d+1)...
# generic: random PSD supported on sites {d, d+1}, restricted to defect-sector (so R commutes with Zall: R Zall = 0)
loc2 = rng.normal(size=(9, 9)) + 1j * rng.normal(size=(9, 9))
Rloc = loc2 @ loc2.conj().T
Pd2 = np.kron(Pd, np.eye(3)); Rloc = Pd2 @ Rloc @ Pd2  # vanishes unless site d is a defect
Rloc *= 2.0 / np.linalg.eigvalsh(Rloc).max()
# embed on sites d,d+1
I_left = np.eye(loc ** d); I_right = np.eye(loc ** (L - d - 2))
R = np.kron(np.kron(I_left, Rloc), I_right)
Am = Bm + R
gap = eigh(Am - Bm, eigvals_only=True).min()
Pdef = np.eye(dim) - Zall
assert np.allclose(R @ Zall, 0)
# worst-case psi in defect sector: largest eigvec of Pdef e^{-sA} Pdef - e^{-lam s/2}... compare via generalized ratio
rows = []
for s in [1, 3, 6, 10]:
    EA = Pdef @ expm(-s * Am) @ Pdef
    EB = Pdef @ expm(-s * Bm) @ Pdef
    # max over psi of <psi|EA|psi>/<psi|EB|psi>: generalized eigenproblem on support of EB
    w, V = eigh(EB)
    keep = w > 1e-300
    Vk = V[:, keep] / np.sqrt(w[keep])
    M = Vk.conj().T @ EA @ Vk
    ratio = np.linalg.eigvalsh((M + M.conj().T) / 2).max()
    # trace with C = projector on high-code-energy defect states
    trA, trB = np.trace(EA).real, np.trace(EB).real
    rows.append(dict(s=s, max_ratio_psi=float(ratio), TrA=float(trA), TrB=float(trB)))
out["toy"] = dict(L=L, tau=tau, lam=lam, min_eig_A_minus_B=float(gap), rows=rows,
                  note="ratio > 1 means e^{-sA} exceeds e^{-sB} on some defect-sector state although A >= B; Tr monotonicity still holds (TrA <= TrB)")
# Part 3: trace-product form with code-side Gibbs factor
X = rng.normal(size=(dim, dim)); X = Pdef @ X @ Zall  # code -> defect insertion
rows3 = []
for a, b in [(2, 2), (5, 5), (2, 10)]:
    tA = np.trace(Zall @ expm(-a * Am) @ X.T @ Pdef @ expm(-b * Am) @ Pdef @ X).real
    tB = np.trace(Zall @ expm(-a * Bm) @ X.T @ Pdef @ expm(-b * Bm) @ Pdef @ X).real
    rows3.append(dict(a=a, b=b, TrA=float(tA), TrB=float(tB), ratio=float(tA / tB)))
# targeted insertion: X = |psi*><c| with psi* the worst defect-sector vector at s=b
for a, b in [(2, 10), (5, 10)]:
    EA = Pdef @ expm(-b * Am) @ Pdef; EB = Pdef @ expm(-b * Bm) @ Pdef
    w, V = eigh(EB); keep = w > 1e-300; Vk = V[:, keep] / np.sqrt(w[keep])
    M = Vk.conj().T @ EA @ Vk; ww, U = np.linalg.eigh((M + M.conj().T) / 2)
    psi = Vk @ U[:, -1]; psi /= np.linalg.norm(psi)
    c = Zall[:, 0] if np.linalg.norm(Zall[:, 0]) > 0 else None
    c = Zall @ np.ones(dim); c /= np.linalg.norm(c)
    Xt = np.outer(psi, c.conj())
    tA = np.trace(Zall @ expm(-a * Am) @ Xt.conj().T @ Pdef @ expm(-b * Am) @ Pdef @ Xt).real
    tB = np.trace(Zall @ expm(-a * Bm) @ Xt.conj().T @ Pdef @ expm(-b * Bm) @ Pdef @ Xt).real
    rows3.append(dict(a=a, b=b, targeted=True, TrA=float(tA), TrB=float(tB), ratio=float(tA / tB)))
out["trace_product"] = rows3
print(json.dumps(out, indent=1))
json.dump(out, open("opineq_counterexample.json", "w"), indent=1)

# Part 4: the correct (Hoelder + Weyl) route holds on the same toy:
# |Tr[X* e^{-sK} X e^{-(beta-s)H}]| <= ||X||^2 (Tr Pdef e^{-beta A} Pdef)^{s/beta} (Tr Z e^{-beta A} Z)^{1-s/beta}
from scipy.linalg import eigh as _eigh
def psd_power_trace(M, beta, P):
    w, V = _eigh(P @ M @ P)
    # restrict to range of P
    Pr = V.conj().T @ P @ V
    keep = np.real(np.diag(Pr)) > 0.5
    return np.exp(-beta * w[keep]).sum()
rows4 = []
for beta, s in [(12, 2), (12, 6), (12, 10)]:
    for targeted in (False, True):
        Xu = X if not targeted else Xt
        lhs = abs(np.trace(Zall @ expm(-(beta - s) * Am) @ Xu.conj().T @ Pdef @ expm(-s * Am) @ Pdef @ Xu))
        TK = psd_power_trace(Am, beta, Pdef); TH = psd_power_trace(Am, beta, Zall)
        rhs = np.linalg.norm(Xu, 2) ** 2 * TK ** (s / beta) * TH ** (1 - s / beta)
        rows4.append(dict(beta=beta, s=s, targeted=targeted, lhs=float(lhs), rhs=float(rhs), holds=bool(lhs <= rhs * (1 + 1e-12))))
out["hoelder_check"] = rows4
print(json.dumps(rows4, indent=1))
json.dump(out, open("opineq_counterexample.json", "w"), indent=1)
