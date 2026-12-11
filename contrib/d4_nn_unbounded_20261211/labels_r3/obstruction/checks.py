"""Finite checks for labels_r3/obstruction (O1, O1', O2b).  numpy only, ~1 min, OMP_NUM_THREADS=1.

1. O1 (stoquastic + label-blind => like labels preferred, SU(n) ferromagnet) on a two-leg ladder of
   hard-core labelled objects with random label-blind non-positive amplitudes (leg hops, rung hop = passing,
   plaquette exchange) and random label-blind diagonal contacts.  Content-sector ground energies.
   Control: the same model with fermionic (Jordan-Wigner) signs, i.e. a non-stoquastic exchange loop:
   mixed contents should then be lowest (Lieb-Mattis side, evasion 1).
2. O1' : Schur complement (Feshbach) of a random stoquastic matrix below spec(QHQ) is stoquastic;
   Brillouin-Wigner truncations are stoquastic order by order; third-order Schrieffer-Wolff need not be.
3. O2b: Gamma_ab = tr[(rho^s_a - rho^s_b) x (rho^p_a - rho^p_b) h] identity on random states.
"""
import itertools, sys, json
import numpy as np

rng = np.random.default_rng(12345)
out = {}

# ---------------------------------------------------------------- 1. O1 on a ladder
def ladder_model(Lr, N, n, pars, fermionic=False, like_pen=0.0):
    sites = [(x, l) for x in range(Lr) for l in (0, 1)]        # zig-zag order j = 2x + l
    idx = {s: j for j, s in enumerate(sites)}
    M = len(sites)
    basis = []
    for occ in itertools.combinations(range(M), N):
        for lab in itertools.product(range(n), repeat=N):
            basis.append((occ, lab))
    pos = {b: i for i, b in enumerate(basis)}
    D = len(basis)
    H = np.zeros((D, D))
    tl, tr, X, Vleg, Vrung, Vdiag = pars
    def state_dict(b):
        return dict(zip(b[0], b[1]))
    def key(d):
        occ = tuple(sorted(d)); return (occ, tuple(d[j] for j in occ))
    def jw_sign(d, i, j):
        # sign for c_j^dag c_i acting on occupied set (ordering by site index), labels ignored
        lo, hi = min(i, j), max(i, j)
        cnt = sum(1 for k in d if lo < k < hi)
        return (-1) ** cnt if fermionic else 1
    bonds_hop = []
    for x in range(Lr):
        for l in (0, 1):
            bonds_hop.append((idx[(x, l)], idx[((x + 1) % Lr, l)], tl))
        bonds_hop.append((idx[(x, 0)], idx[(x, 1)], tr))
    contacts = []
    for x in range(Lr):
        for l in (0, 1):
            contacts.append((idx[(x, l)], idx[((x + 1) % Lr, l)], Vleg))
        contacts.append((idx[(x, 0)], idx[(x, 1)], Vrung))
        contacts.append((idx[(x, 0)], idx[((x + 1) % Lr, 1)], Vdiag))
        contacts.append((idx[(x, 1)], idx[((x + 1) % Lr, 0)], Vdiag))
    for b in basis:
        d = state_dict(b); i0 = pos[b]
        H[i0, i0] += sum(V + (like_pen if d[i] == d[j] else 0.0) for (i, j, V) in contacts if i in d and j in d)
        for (i, j, t) in bonds_hop:
            for (a, c) in ((i, j), (j, i)):
                if a in d and c not in d:
                    d2 = dict(d); lab = d2.pop(a); d2[c] = lab
                    s = jw_sign(d, a, c)
                    # ring boundary: for fermions add parity factor when hop wraps (treat as periodic in
                    # JW order with (-1)^(N-1) twist -> choose N odd so no twist issue)
                    H[pos[key(d2)], i0] += -abs(t) * s
        # plaquette exchange X: (x,0)(x+1,1) <-> (x,1)(x+1,0) objects move diagonally both (label-carrying)
        for x in range(Lr):
            a0, a1 = idx[(x, 0)], idx[((x + 1) % Lr, 1)]
            b0, b1 = idx[(x, 1)], idx[((x + 1) % Lr, 0)]
            if a0 in d and a1 in d and b0 not in d and b1 not in d:
                for perm in ((b0, b1), (b1, b0)):     # two label correspondences
                    d2 = dict(d); la, lb = d2.pop(a0), d2.pop(a1); d2[perm[0]] = la; d2[perm[1]] = lb
                    s = 1
                    if fermionic:
                        # sign of moving two fermions: product of two successive single hops
                        dd = dict(d); s1 = jw_sign(dd, a0, perm[0]); l0 = dd.pop(a0); dd[perm[0]] = l0
                        s2 = jw_sign(dd, a1, perm[1]); s = s1 * s2
                    k2 = pos[key(d2)]
                    H[k2, i0] += -abs(X) * s; H[i0, k2] += -abs(X) * s
    H = 0.5 * (H + H.T) if False else H
    assert np.allclose(H, H.T), "not Hermitian"
    contents = {}
    for i, b in enumerate(basis):
        c = tuple(sorted(np.bincount(b[1], minlength=n), reverse=True))
        cc = tuple(np.bincount(b[1], minlength=n))
        contents.setdefault(cc, []).append(i)
    res = {}
    for cc, ids in contents.items():
        e = np.linalg.eigvalsh(H[np.ix_(ids, ids)])[0]
        key_c = tuple(sorted(cc, reverse=True))
        res[key_c] = min(res.get(key_c, 1e9), e)
    return res

o1 = []
for trial in range(4):
    pars = (rng.uniform(0.3, 1.5), rng.uniform(0.3, 1.5), rng.uniform(0, 1.0),
            rng.uniform(-1, 2), rng.uniform(-1, 2), rng.uniform(-1, 2))
    for ferm in (False, True):
        r = ladder_model(4, 3, 3, pars, fermionic=ferm)
        o1.append({"pars": [round(p, 3) for p in pars], "fermionic": ferm,
                   "E(3,0,0)": round(r[(3, 0, 0)], 6), "E(2,1,0)": round(r[(2, 1, 0)], 6),
                   "E(1,1,1)": round(r[(1, 1, 1)], 6)})
        print(o1[-1]); sys.stdout.flush()
out["O1_ladder_L4_N3_n3"] = o1
# O3: label-dependent contact (like-pair penalty gamma; Gamma_ab = 2 gamma per contact) on bosonic blind model
o3 = []
pars = (0.8, 0.6, 0.3, 0.5, 0.2, 0.1)
for g in (-0.2, -0.05, 0.05, 0.2):
    r = ladder_model(4, 3, 3, pars, fermionic=False, like_pen=g)
    o3.append({"like_pen": g, "E(3,0,0)": round(r[(3, 0, 0)], 6), "E(2,1,0)": round(r[(2, 1, 0)], 6),
               "E(1,1,1)": round(r[(1, 1, 1)], 6)}); print(o3[-1])
out["O3_bosonic_like_penalty"] = o3

# ---------------------------------------------------------------- 2. O1'
def rand_stoq(D, p=0.4):
    A = -np.abs(rng.normal(size=(D, D))) * (rng.random((D, D)) < p)
    A = A + A.T; np.fill_diagonal(A, rng.normal(size=D) * 3)
    return A
fes = []
for trial in range(200):
    D, dP = 14, 5
    H = rand_stoq(D)
    P, Q = np.arange(dP), np.arange(dP, D)
    HQ = H[np.ix_(Q, Q)]; lamQ = np.linalg.eigvalsh(HQ)[0]
    E = lamQ - rng.uniform(0.01, 3)
    S = H[np.ix_(P, P)] - H[np.ix_(P, Q)] @ np.linalg.solve(HQ - E * np.eye(len(Q)), H[np.ix_(Q, P)])
    off = S - np.diag(np.diag(S))
    fes.append(float(off.max()))
out["O1prime_feshbach_max_offdiag"] = max(fes)
print("Feshbach: max off-diagonal over 200 random cases =", max(fes))

# third-order SW counterexample search: H0 diagonal with degenerate P (E=0) and Q energies >0, V stoquastic
def sw3(H0d, V, P, Q):
    Pm = np.zeros_like(V); Pm[np.ix_(P, P)] = np.eye(len(P))
    R = np.zeros_like(V)
    for q in Q: R[q, q] = -1.0 / H0d[q]
    PVP = Pm @ V @ Pm
    t2 = Pm @ V @ R @ V @ Pm
    t3 = Pm @ V @ R @ V @ R @ V @ Pm - 0.5 * (Pm @ V @ R @ R @ V @ PVP + PVP @ V @ R @ R @ V @ Pm)
    return PVP[np.ix_(P, P)], t2[np.ix_(P, P)], t3[np.ix_(P, P)]
worst2, worst3 = -1e9, -1e9
for trial in range(300):
    D, dP = 10, 4
    H0d = np.concatenate([np.zeros(dP), rng.uniform(1, 3, D - dP)])
    V = rand_stoq(D, 0.5) * 0.3
    P, Q = np.arange(dP), np.arange(dP, D)
    a1, a2, a3 = sw3(H0d, V, P, Q)
    worst2 = max(worst2, float((a2 - np.diag(np.diag(a2))).max()))
    worst3 = max(worst3, float((a3 - np.diag(np.diag(a3))).max()))
out["SW2_max_offdiag"] = worst2; out["SW3_max_offdiag"] = worst3
print("SW order 2 max off-diag:", worst2, " SW order 3 max off-diag:", worst3)

# ---------------------------------------------------------------- 3. O2b identity
def rand_rho(D):
    A = rng.normal(size=(D, D)) + 1j * rng.normal(size=(D, D)); r = A @ A.conj().T; return r / np.trace(r)
errs = []
for trial in range(50):
    Ds = 4
    h = rng.normal(size=(Ds * Ds, Ds * Ds)) + 1j * rng.normal(size=(Ds * Ds, Ds * Ds)); h = h + h.conj().T
    sa, pa, sb, pb = (rand_rho(Ds) for _ in range(4))
    u = lambda s, p: np.trace(np.kron(s, p) @ h).real
    G = u(sa, pa) + u(sb, pb) - u(sa, pb) - u(sb, pa)
    G2 = np.trace(np.kron(sa - sb, pa - pb) @ h).real
    errs.append(abs(G - G2))
out["O2b_identity_max_err"] = max(errs)
print("O2b identity max err", max(errs))
json.dump(out, open("checks.json", "w"), indent=1)
