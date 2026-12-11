"""Independent test of fr9 Theorem S (soft/hard factorization) -- adversary, Lemma E team, Dec 11 2026.
Own Fock-space code (no fr9lib). Random complex Hermitian h on M modes with forced exact zero levels and near-zero
levels; random words: products of c_y(t), c_y^dag(t) and interacting even insertions exp(t_j-dependent) evaluated
as plain operator products in arbitrary order; sectors A and P. LHS: Tr[Theta e^{-beta H0} x_1...x_r].
RHS: Theorem S, implemented from the README formula (Koszul sign kappa(S), Pfaffian of hard 2-pt values, soft trace
in a 2^m Fock space built separately). Also an adversarial case: delta placed exactly at a level (|eps|=delta goes hard).
"""
import itertools, json, numpy as np
from pathlib import Path
rng = np.random.default_rng(7)

def fock_ops(M):
    I = np.eye(2); Z = np.diag([1., -1.]); a = np.array([[0., 1.], [0., 0.]])
    ops = []
    for y in range(M):
        mats = [Z] * y + [a] + [I] * (M - y - 1)
        op = mats[0]
        for m in mats[1:]: op = np.kron(op, m)
        ops.append(op.astype(complex))
    return ops

def pf(A):
    n = A.shape[0]
    if n == 0: return 1.0 + 0j
    if n % 2: return 0j
    s = 0j
    for j in range(1, n):
        if A[0, j] == 0: continue
        idx = [k for k in range(1, n) if k != j]
        s += (-1) ** (j - 1) * A[0, j] * pf(A[np.ix_(idx, idx)])
    return s

def expmh(Hm, s):
    e, U = np.linalg.eigh(Hm); return (U * np.exp(-s * e)) @ U.conj().T

def test(M, eps, beta, delta, r, sector, seed):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(M, M)) + 1j * rng.normal(size=(M, M)); U, _ = np.linalg.qr(X)
    h = (U * eps) @ U.conj().T
    c = fock_ops(M); cd = [o.conj().T for o in c]
    H0 = sum(h[i, j] * cd[i] @ c[j] for i in range(M) for j in range(M))
    N = sum(cd[i] @ c[i] for i in range(M)); Par = expmh(N, 1j * np.pi).real.astype(complex)  # (-1)^N
    Theta = Par if sector == "P" else np.eye(2 ** M)
    # word: r elementary factors (kind, y, t)
    ts = rng.uniform(0, beta, r)
    if ORDERED: ts = np.sort(ts)[::-1]      # time-ordered (T_F order): bounded norms, no cancellation
    word = [(rng.choice(["c", "cd"]), int(rng.integers(M)), float(t)) for t in ts]
    def elem(kind, y, t):
        op = c[y] if kind == "c" else cd[y]
        return expmh(H0, -t) @ op @ expmh(H0, t)
    L = Theta @ expmh(H0, beta)
    for w in word: L = L @ elem(*w)
    lhs = np.trace(L)
    # RHS: mode basis
    soft = [k for k in range(M) if abs(eps[k]) < delta]; hard = [k for k in range(M) if k not in soft]
    sg = -1 if sector == "P" else 1
    Z1 = np.prod([1 + sg * np.exp(-beta * eps[k]) for k in hard])
    # coefficient of mode k in elementary factor: c_y(t) = sum_k U[y,k] e^{-t eps_k} a_k ; c_y^dag(t) = sum_k conj(U[y,k]) e^{t eps_k} a_k^dag
    def coeffs(kind, y, t):
        if kind == "c": return {k: U[y, k] * np.exp(-t * eps[k]) for k in range(M)}
        return {k: np.conj(U[y, k]) * np.exp(t * eps[k]) for k in range(M)}
    def two(wi, wj):  # omega_b(x_i^(1) x_j^(1)) for i before j in operator order
        (ki, yi, ti), (kj, yj, tj) = wi, wj
        ci, cj = coeffs(*wi), coeffs(*wj); s = 0j
        for k in hard:
            den = 1 + sg * np.exp(-beta * eps[k])
            if ki == "c" and kj == "cd":   # <a_k a_k^dag> (bare, t-dependence in coeffs)
                s += ci[k] * cj[k] / den
            elif ki == "cd" and kj == "c":  # <a_k^dag a_k>
                s += ci[k] * cj[k] * sg * np.exp(-beta * eps[k]) / den
        return s
    m = len(soft)
    if m:
        bs = fock_ops(m); bds = [o.conj().T for o in bs]
        Hs = sum(eps[k] * bds[i] @ bs[i] for i, k in enumerate(soft))
        Ns = sum(bds[i] @ bs[i] for i in range(m)); Ths = expmh(Ns, 1j * np.pi).real.astype(complex) if sector == "P" else np.eye(2 ** m)
    rhs = 0j
    for S in itertools.chain.from_iterable(itertools.combinations(range(r), q) for q in range(r + 1)):
        if len(S) % 2 or (r - len(S)) % 2: continue
        if len(S) and not m: continue
        Sset = set(S)
        kap = (-1) ** sum(1 for i in S for j in range(r) if j > i and j not in Sset)
        H_idx = [j for j in range(r) if j not in Sset]
        A = np.zeros((len(H_idx), len(H_idx)), complex)
        for a_, i in enumerate(H_idx):
            for b_, j in enumerate(H_idx):
                if a_ < b_: A[a_, b_] = two(word[i], word[j]); A[b_, a_] = -A[a_, b_]
        P = pf(A)
        if m:
            T = Ths @ expmh(Hs, beta)
            for i in S:
                kind, y, t = word[i]; co = coeffs(*word[i])
                op = sum(co[k] * (bs[ii] if kind == "c" else bds[ii]) for ii, k in enumerate(soft))
                T = T @ op
            st = np.trace(T)
        else:
            st = 1.0
        rhs += kap * P * st
    rhs *= Z1
    scale = np.trace(expmh(H0, beta)).real
    return dict(M=M, m=m, sector=sector, delta=delta, r=r, lhs=complex(lhs), rhs=complex(rhs),
                relerr=float(abs(lhs - rhs) / max(abs(lhs), 1e-300)), err_over_Z=float(abs(lhs - rhs) / scale))

import sys
ORDERED = True
out = []
cases = [
    (5, np.array([0.0, 0.0, 0.3, -0.7, 1.1]), 4.0),       # two exact zeros
    (5, np.array([0.0, 1e-9, -0.4, 0.9, -1.3]), 3.0),     # exact + near zero (beta=10 loses ~1e-4 to roundoff: e^{beta*spread} ~ e^26)
    (6, np.array([0.0, 0.25, -0.25, 0.5, -0.8, 1.0]), 3.0),
]
for M, eps, beta in cases:
    for sector in ("A", "P"):
        for delta in (1e-6, 0.26, 0.25, 2.0):          # 0.25: a level exactly at |eps| = delta goes HARD
            for r in (2, 4, 6):
                for seed in range(3):
                    res = test(M, eps, beta, delta, r, sector, 1000 * r + seed + int(100 * delta))
                    out.append(res)
for o in out: o["ordered"] = ORDERED
ORDERED = False
for M, eps, beta in cases[2:]:          # unordered words only where norms are moderate (beta*spread <= 6)
    for sector in ("A", "P"):
        for delta in (1e-6, 0.26, 0.25, 2.0):
            for r in (2, 4, 6):
                for seed in range(3):
                    res = test(M, eps, beta, delta, r, sector, 7000 + 1000 * r + seed + int(100 * delta)); res["ordered"] = False
                    out.append(res)
worst = max(o["err_over_Z"] for o in out)
print("cases", len(out), "worst |lhs-rhs|/Z0 =", worst, " worst relerr (|lhs|>1e-8 Z0):",
      max(o["relerr"] for o in out if abs(o["lhs"]) > 1e-8 * 1))
json.dump(dict(worst_err_over_Z=worst, cases=out), open(Path(__file__).with_name("fr9_indep.json"), "w"), indent=1, default=str)
