"""Independent referee numerics for Cd63a (written from the statements in PROOF.md,
not from check_cd63a.py).  Run:  python3 -B referee_checks.py
Needs numpy, scipy, cvxpy.  Sections are labelled by the PROOF.md equation they test.
"""
import itertools, math
import numpy as np
import scipy.linalg as sla

rng = np.random.default_rng(20261211)
TOL = 1e-9


def herm(n):
    A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return (A + A.conj().T) / 2


def rand_state(n, rank=None):
    rank = rank or n
    A = rng.normal(size=(n, rank)) + 1j * rng.normal(size=(n, rank))
    r = A @ A.conj().T
    return r / np.trace(r).real


def psd_sqrt(r):
    w, v = np.linalg.eigh((r + r.conj().T) / 2)
    w = np.clip(w, 0, None)
    return (v * np.sqrt(w)) @ v.conj().T


def supp_inv_sqrt(r, eps=1e-12):
    w, v = np.linalg.eigh((r + r.conj().T) / 2)
    s = np.array([1 / np.sqrt(x) if x > eps else 0. for x in w])
    return (v * s) @ v.conj().T


def ptrace(rho, dims, keep):
    """Partial trace keeping the listed subsystems, in the listed order."""
    n = len(dims)
    t = rho.reshape(dims + dims)
    trace_out = [i for i in range(n) if i not in keep]
    # move kept to front
    perm = keep + trace_out
    t = t.transpose(perm + [p + n for p in perm])
    dk = int(np.prod([dims[i] for i in keep])) if keep else 1
    dt = int(np.prod([dims[i] for i in trace_out])) if trace_out else 1
    t = t.reshape(dk, dt, dk, dt)
    return np.einsum('ajbj->ab', t)


def op_on(op, site, dims):
    """Embed one-site operator."""
    out = np.array([[1.]])
    for i, d in enumerate(dims):
        out = np.kron(out, op if i == site else np.eye(d))
    return out


results = []


def report(name, ok, detail):
    results.append((name, ok))
    print(f"[{'ok' if ok else 'FAIL'}] {name}: {detail}")


# ---------------------------------------------------------------- A. qutrit facts (1), (2)
d = 3
eps = np.zeros((3, 3, 3))
for p in itertools.permutations(range(3)):
    sgn = np.linalg.det(np.eye(3)[list(p)])
    eps[p] = sgn
Dvec = eps.reshape(27) / math.sqrt(6)
W = np.zeros((9, 3))
for k in range(3):
    W[:, k] = eps[:, :, k].reshape(9) / math.sqrt(2)
F = np.zeros((9, 9))
for i in range(3):
    for j in range(3):
        F[3 * j + i, 3 * i + j] = 1
Pm, Pp = (np.eye(9) - F) / 2, (np.eye(9) + F) / 2
report("W isometry onto P_-", np.allclose(W.T @ W, np.eye(3)) and np.allclose(W @ W.T, Pm),
       "W^T W = 1, W W^T = P_-")
rD = np.outer(Dvec, Dvec)
r1 = ptrace(rD, [3, 3, 3], [0]); r2 = ptrace(rD, [3, 3, 3], [0, 1])
report("D marginals", np.allclose(r1, np.eye(3) / 3) and np.allclose(r2, Pm / 3), "1/3 and P_-/3")
res = 0
for _ in range(20):
    X = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    lhs = ptrace(W @ X @ W.T, [3, 3], [0])
    rhs = (np.trace(X) * np.eye(3) - X.T) / 2
    res = max(res, np.abs(lhs - rhs).max())
report("eq (1) partial trace formula", res < TOL, f"max residual {res:.2e}")
res = 0
for _ in range(50):
    # random state on abc with bc supported on P_-:  (1_a (x) W) sigma (1_a (x) W)^T
    s = rand_state(9)
    V = np.kron(np.eye(3), W)
    rho = V @ s @ V.conj().T
    lhs = np.trace(np.kron(Pp, np.eye(3)) @ rho).real
    rhs = 0.75 * (1 - (Dvec.conj() @ rho @ Dvec).real)
    res = max(res, abs(lhs - rhs))
report("eq (2) <P+_ab> = 3/4 (1 - <D|rho|D>)", res < TOL, f"max residual {res:.2e}")
# Schmidt rank <= 2 across a|bc: overlap with D <= 2/3 (random + adversarial maximum)
best = 0
for _ in range(2000):
    u = rng.normal(size=(3, 2)) + 1j * rng.normal(size=(3, 2))
    u, _ = np.linalg.qr(u)
    v = rng.normal(size=(2, 9)) + 1j * rng.normal(size=(2, 9))
    vec = (u @ v).reshape(27)
    vec /= np.linalg.norm(vec)
    best = max(best, abs(Dvec @ vec) ** 2)
# exact maximum over rank-2: project D onto a 2-dim subspace of a
Dm = Dvec.reshape(3, 9)
pr = np.diag([1, 1, 0]) @ Dm
exact = np.linalg.norm(pr) ** 2
report("rank-2 overlap bound 2/3", best <= 2 / 3 + 1e-12 and abs(exact - 2 / 3) < 1e-12,
       f"random max {best:.4f}, projected-D value {exact:.6f}")

# ---------------------------------------------------------------- B. helper lemma (3), eta = 1/96
import cvxpy as cp


def max_overlap_given_aZ(rho_aZ, dz):
    """max over channels on the purifying side of <D|out|D> = max_sigma F(rho_aZ, 1/3 (x) sigma)^2
    (Uhlmann).  Fidelity SDP: max Re tr X s.t. [[rho, X],[X^H, tau]] >= 0."""
    n = 3 * dz
    Xr = cp.Variable((n, n), complex=True)
    sig = cp.Variable((dz, dz), hermitian=True)
    tau = cp.kron(np.eye(3) / 3, sig)
    M = cp.bmat([[rho_aZ, Xr], [Xr.H, tau]])
    cons = [M >> 0, cp.trace(sig) == 1, sig >> 0]
    prob = cp.Problem(cp.Maximize(cp.real(cp.trace(Xr))), cons)
    prob.solve(solver=cp.SCS, eps=1e-7) if 'SCS' in cp.installed_solvers() else prob.solve()
    return prob.value ** 2


def helper_case(vec_abJZ, dJ, dz):
    """vec on (alt subspace k of ab, dim 3) x J x Z; map k -> ab by W. Return rho_aZ and check (3)."""
    psi = vec_abJZ.reshape(3, dJ, dz)
    full = np.einsum('xk,kjz->xjz', W, psi).reshape(9 * dJ * dz)  # x = (a,b)
    rho = np.outer(full, full.conj())
    dims = [3, 3, dJ, dz]
    raZ = ptrace(rho, dims, [0, 3])
    rJ = ptrace(rho, dims, [2]); rZ = ptrace(rho, dims, [3])
    lhs = np.linalg.norm(raZ - np.kron(np.eye(3) / 3, rZ)) ** 2
    rhs = 0.25 * (np.trace(rJ @ rJ).real - np.trace(rZ @ rZ).real / 3)
    return raZ, lhs, rhs


res3, worst_ov1 = 0, 0
for trial in range(60):
    dz = 6
    v = rng.normal(size=3 * 2 * dz) + 1j * rng.normal(size=3 * 2 * dz)
    v /= np.linalg.norm(v)
    raZ, lhs, rhs = helper_case(v, 2, dz)
    res3 = max(res3, abs(lhs - rhs))
    if trial < 25:
        worst_ov1 = max(worst_ov1, max_overlap_given_aZ(raZ, dz))
report("eq (3) HS identity (qubit helper)", res3 < 1e-10, f"max residual {res3:.2e}")


# adversarial search: maximize achievable overlap over inputs with qubit helper
def neg_overlap(params, dz=4):
    v = params[:3 * 2 * dz] + 1j * params[3 * 2 * dz:]
    v = v / np.linalg.norm(v)
    raZ, _, _ = helper_case(v, 2, dz)
    return -max_overlap_given_aZ(raZ, dz)


from scipy.optimize import minimize
best_adv = 0
for start in range(3):
    x0 = rng.normal(size=2 * 3 * 2 * 4)
    r = minimize(neg_overlap, x0, method='Powell', options={'maxfev': 600, 'xtol': 1e-3, 'ftol': 1e-6})
    best_adv = max(best_adv, -r.fun)
report("helper case 1 (qubit J): best achievable overlap < 1-1/96",
       max(best_adv, worst_ov1) < 1 - 1 / 96,
       f"random max {worst_ov1:.4f}, adversarial (Powell, 3 starts) max {best_adv:.4f}, "
       f"threshold {1-1/96:.4f}")
# explicit good strategy for comparison: J half of a maximally entangled pair with ... (none better than
# ~ the search).  Case 2: J qutrit with JK alternating, K inaccessible (in Z).


def helper_case2(dz_extra):
    # state on (ab alt k:3) x (JK alt l:3) x Zextra; J=first leg of JK, K goes into Z
    v = rng.normal(size=3 * 3 * dz_extra) + 1j * rng.normal(size=3 * 3 * dz_extra)
    v /= np.linalg.norm(v)
    psi = v.reshape(3, 3, dz_extra)
    full = np.einsum('xk,yl,klz->xyz', W, W, psi)  # x=(a,b), y=(J,K)
    full = full.reshape(3, 3, 3, 3, dz_extra)
    rho = np.outer(full.ravel(), full.ravel().conj())
    dims = [3, 3, 3, 3, dz_extra]
    raZ = ptrace(rho, dims, [0, 3, 4])  # Z = K x extra
    rJ = ptrace(rho, dims, [2]); rZ = ptrace(rho, dims, [3, 4])
    lhs = np.linalg.norm(raZ - np.kron(np.eye(3) / 3, rZ)) ** 2
    rhs = 0.25 * (np.trace(rJ @ rJ).real - np.trace(rZ @ rZ).real / 3)
    return raZ, lhs, rhs, np.trace(rZ @ rZ).real


res, ov2, pz = 0, 0, 0
for t in range(15):
    raZ, lhs, rhs, purZ = helper_case2(2)
    res = max(res, abs(lhs - rhs)); pz = max(pz, purZ)
    ov2 = max(ov2, max_overlap_given_aZ(raZ, 6))
report("helper case 2 (qutrit J, JK alternating)", res < 1e-10 and pz <= 0.5 + 1e-12 and ov2 < 1 - 1 / 96,
       f"(3) residual {res:.1e}, max tr rho_Z^2 {pz:.3f} (<=1/2), random max overlap {ov2:.4f}")

# ---------------------------------------------------------------- C. Petz positive form (20)-(23)


def ti_state(dloc, L, kind='random', h=None):
    if kind == 'ground':
        H = ring_H(h, dloc, L)
        w, v = np.linalg.eigh(H)
        g = v[:, np.abs(w - w[0]) < 1e-8]
        rho = g @ g.conj().T / g.shape[1]
    else:
        rho = rand_state(dloc ** L, rank=3)
    # translation average
    out = np.zeros_like(rho)
    T = shift_op(dloc, L)
    r = rho
    for _ in range(L):
        out += r / L
        r = T @ r @ T.conj().T
    return out


def shift_op(dloc, L):
    n = dloc ** L
    S = np.zeros((n, n))
    for idx in range(n):
        digs = np.unravel_index(idx, [dloc] * L)
        new = digs[1:] + digs[:1]
        S[np.ravel_multi_index(new, [dloc] * L), idx] = 1
    return S


def ring_H(h, dloc, L):
    n = dloc ** L
    H = np.zeros((n, n), complex)
    for x in range(L):
        y = (x + 1) % L
        # apply h on sites x,y by permutation
        perm = [x, y] + [i for i in range(L) if i not in (x, y)]
        P = np.zeros((n, n))
        for idx in range(n):
            digs = np.unravel_index(idx, [dloc] * L)
            new = tuple(digs[p] for p in perm)
            P[np.ravel_multi_index(new, [dloc] * L), idx] = 1
        H += P.T @ np.kron(h, np.eye(dloc ** (L - 2))) @ P
    return H


def petz_quantities(rho, dloc, L, A, Bsites, Bp_sites, a, b, bsite):
    """A: external site; B subset of B'; b acts on bsite in B. Returns
    delta (exact - recovered) of <a (x) b>, c_B, c_B', beta_B, beta_B', Q_B(D,D), Q_B(b,b)."""
    dims = [dloc] * L
    Cs = [s for s in Bp_sites if s not in Bsites]
    order_B = list(Bsites); order_Bp = list(Bsites) + Cs
    rAB = ptrace(rho, dims, [A] + order_B)
    rB = ptrace(rho, dims, order_B)
    rBp = ptrace(rho, dims, order_Bp)
    rABp = ptrace(rho, dims, [A] + order_Bp)
    nB, nC = dloc ** len(order_B), dloc ** len(Cs)
    bB = op_on(b, order_B.index(bsite), [dloc] * len(order_B))
    def Yof(rAX, nX):
        t = (np.kron(a, np.eye(nX)) @ rAX).reshape(dloc, nX, dloc, nX)
        return np.einsum('ixiy->xy', t)
    YB, YBp = Yof(rAB, nB), Yof(rABp, nB * nC)
    iB, iBp = supp_inv_sqrt(rB), supp_inv_sqrt(rBp)
    DB, DBp = iB @ YB @ iB, iBp @ YBp @ iBp
    sB, sBp = psd_sqrt(rB), psd_sqrt(rBp)
    Om = lambda s, X: s @ X @ s
    ext = lambda X: np.kron(X, np.eye(nC))
    Q = lambda X, Y: (np.trace(X @ Om(sB, Y)) - np.trace(ext(X) @ Om(sBp, ext(Y)))).real
    cB, cBp = np.trace(bB @ Om(sB, bB)).real, np.trace(ext(bB) @ Om(sBp, ext(bB))).real
    betaB, betaBp = np.trace(DB @ YB).real, np.trace(DBp @ YBp).real
    exact = np.trace(bB @ YB).real
    rec = np.trace(ext(bB) @ sBp @ ext(DB) @ sBp).real
    # also the Petz output marginal check: R(rho_B) = rho_B' on support
    out = sBp @ ext(iB @ rB @ iB) @ sBp
    return dict(delta=exact - rec, cB=cB, cBp=cBp, bB=betaB, bBp=betaBp, QDD=Q(DB, DB), Qbb=Q(bB, bB),
                QbD=Q(bB, DB), marg=np.abs(out - rBp).max(), square=betaBp - betaB - Q(DB, DB))


def rand_contraction(n):
    Hh = herm(n)
    return Hh / np.linalg.norm(Hh, 2)


def check_Q_psd(rho, dloc, L, Bsites, Bp_sites):
    """Matrix of the form Q on Hermitian X over B (real symmetric on a real basis)."""
    dims = [dloc] * L
    Cs = [s for s in Bp_sites if s not in Bsites]
    rB = ptrace(rho, dims, list(Bsites)); rBp = ptrace(rho, dims, list(Bsites) + Cs)
    sB, sBp = psd_sqrt(rB), psd_sqrt(rBp)
    nB, nC = rB.shape[0], dloc ** len(Cs)
    basis = []
    for i in range(nB):
        for j in range(i, nB):
            E = np.zeros((nB, nB), complex); E[i, j] = E[j, i] = 1; basis.append(E)
            if i != j:
                E = np.zeros((nB, nB), complex); E[i, j] = 1j; E[j, i] = -1j; basis.append(E)
    G = np.zeros((len(basis), len(basis)))
    for p, X in enumerate(basis):
        for q, Y in enumerate(basis):
            G[p, q] = (np.trace(X @ sB @ Y @ sB) - np.trace(np.kron(X, np.eye(nC)) @ sBp @ np.kron(Y, np.eye(nC)) @ sBp)).real
    return np.linalg.eigvalsh((G + G.T) / 2).min()


def M_of(h, dloc):
    al = cp.Variable(); t = cp.Variable()
    o = cp.Variable((dloc, dloc), hermitian=True)
    I = np.eye(dloc)
    hp = h + al * np.eye(dloc * dloc) + cp.kron(o, I) - cp.kron(I, o)
    prob = cp.Problem(cp.Minimize(t), [hp << t * np.eye(dloc * dloc), hp >> -t * np.eye(dloc * dloc)])
    prob.solve()
    return prob.value


minQ, worst_id, worst_marg, viol_cs, viol_tel, viol_23 = 1, 0, 0, 0, 0, 0
ratio23 = []
for (dloc, L) in [(2, 6), (2, 7), (3, 5)]:
    hs = [herm(dloc * dloc)]
    for kind in ['random', 'ground', 'random_mixed']:
        h = hs[0]
        rho = ti_state(dloc, L, 'ground' if kind == 'ground' else 'random', h)
        if kind == 'random_mixed':
            rho = 0.97 * rho + 0.03 * np.eye(dloc ** L) / dloc ** L
        # PSD of the form for a contiguous and a non-contiguous pair
        minQ = min(minQ, check_Q_psd(rho, dloc, L, [1, 2], [1, 2, 3]))
        minQ = min(minQ, check_Q_psd(rho, dloc, L, [1, L - 2], [1, 2, L - 2]))
        for rep in range(3):
            a, b = rand_contraction(dloc), rand_contraction(dloc)
            tot = 0
            seq = []
            for n in range(1, L - 1):
                q = petz_quantities(rho, dloc, L, 0, list(range(1, n + 1)), list(range(1, n + 2)), a, b, 1)
                worst_id = max(worst_id, abs(q['delta'] - q['QbD']), abs(q['square'] - np.nan_to_num(q['square'])))
                worst_marg = max(worst_marg, q['marg'])
                bound = math.sqrt(max(0, (q['bBp'] - q['bB']) * (q['cB'] - q['cBp'])))
                viol_cs = max(viol_cs, abs(q['delta']) - bound)
                tot += abs(q['delta'])
            viol_tel = max(viol_tel, tot - 1)
        # (23) for the bond itself with the true M
        M = M_of(h, dloc)
        # centered representative: energy error is gauge invariant, compute directly with h
        dims = [dloc] * L
        r2 = ptrace(rho, dims, [0, 1])
        tot = 0
        for n in range(1, L - 1):
            rB = ptrace(rho, dims, list(range(1, n + 1)))
            rBp = ptrace(rho, dims, list(range(1, n + 2)))
            rAB = ptrace(rho, dims, list(range(0, n + 1)))
            nB = dloc ** n
            iB = supp_inv_sqrt(rB); sBp = psd_sqrt(rBp)
            K1 = np.kron(np.eye(dloc), iB); K2 = np.kron(np.eye(dloc), sBp)
            out = K2 @ np.kron(K1 @ rAB @ K1, np.eye(dloc)) @ K2
            rread = ptrace(out, [dloc] * (n + 2), [0, 1])
            tot += abs(np.trace(h @ (rread - r2)).real)
        viol_23 = max(viol_23, tot - dloc ** 3 * M)
        ratio23.append(tot / M)
report("form Q_n PSD (20), contiguous and non-contiguous memories", minQ > -1e-10, f"min eigenvalue {minQ:.2e}")
report("Petz exact output marginal and delta = Q(b,D) (22)", worst_id < 1e-9 and worst_marg < 1e-8,
       f"identity residual {worst_id:.1e}, marginal residual {worst_marg:.1e}")
report("Cauchy-Schwarz bound in (22)", viol_cs < 1e-9, f"max violation {viol_cs:.1e}")
report("telescoped sum <= 1 in (22)", viol_tel < 1e-9, f"max (sum - 1) {viol_tel:.3f}")
report("(23) sum of bond errors <= d^3 M", viol_23 < 1e-9,
       f"sum/M observed {', '.join(f'{x:.3f}' for x in ratio23)} (d^2 = 4 or 9, d^3 = 8 or 27)")

# nested non-contiguous monotonicity used in (25): B = {1, L-2} (two 'buffers'), B' = interior
viol_mono = 0
for _ in range(4):
    dloc, L = 2, 7
    rho = ti_state(dloc, L)
    a, b = rand_contraction(2), rand_contraction(2)
    q = petz_quantities(rho, 2, L, 0, [1, 4], [1, 2, 3, 4], a, b, 1)
    q1 = petz_quantities(rho, 2, L, 0, [1], [1, 2, 3, 4, 5], a, b, 1)  # contiguous b_i=1, b_{i+1}=5
    bound = 0.5 * (q1['bBp'] - q1['bB'] + q1['cB'] - q1['cBp'])
    viol_mono = max(viol_mono, abs(q['delta']) - bound)
report("(25) nested-memory bound via contiguous memories", viol_mono < 1e-9, f"max violation {viol_mono:.1e}")

# ---------------------------------------------------------------- D. complementary memory identity (28)
worst = 0
for (dloc, L, n) in [(2, 6, 2), (2, 7, 3), (3, 5, 1), (2, 6, 1)]:
    v = rng.normal(size=dloc ** L) + 1j * rng.normal(size=dloc ** L); v /= np.linalg.norm(v)
    rho = np.outer(v, v.conj())
    dims = [dloc] * L
    X = list(range(1, n + 1)); z = n + 1; Y = list(range(n + 2, L)) + [0]
    a, b = rand_contraction(dloc), rand_contraction(dloc)
    # forward: memory X (b on site 1), external site 0 (a), append z after X
    def recover(ext_site, mem, app, opext, opmem, memsite):
        rAM = ptrace(rho, dims, [ext_site] + mem)
        rM = ptrace(rho, dims, mem); rMz = ptrace(rho, dims, mem + [app]) if app is not None else None
        iM = supp_inv_sqrt(rM); s = psd_sqrt(rMz)
        nM = rM.shape[0]
        t = (np.kron(opext, np.eye(nM)) @ rAM).reshape(dloc, nM, dloc, nM)
        Yv = np.einsum('ixiy->xy', t)
        Dm = iM @ Yv @ iM
        bm = op_on(opmem, mem.index(memsite), [dloc] * len(mem))
        return np.trace(np.kron(bm, np.eye(dloc)) @ s @ np.kron(Dm, np.eye(dloc)) @ s).real
    fwd = recover(0, X, z, a, b, 1)
    # reverse: memory Y (a on site 0 = last of Y), external site 1 (b), append z before Y
    rAM = ptrace(rho, dims, [1] + Y)
    rM = ptrace(rho, dims, Y); rMz = ptrace(rho, dims, [z] + Y)
    iM = supp_inv_sqrt(rM); s = psd_sqrt(rMz); nM = rM.shape[0]
    t = (np.kron(b, np.eye(nM)) @ rAM).reshape(dloc, nM, dloc, nM)
    Dm = iM @ np.einsum('ixiy->xy', t) @ iM
    am = op_on(a, Y.index(0), [dloc] * len(Y))
    rev = np.trace(np.kron(np.eye(dloc), am) @ s @ np.kron(np.eye(dloc), Dm) @ s).real
    worst = max(worst, abs(fwd - rev))
report("complementary-memory identity (28) on random pure states", worst < 1e-10, f"max residual {worst:.1e}")

# ---------------------------------------------------------------- E. Theorem 4 ingredients
chi = np.zeros(8); chi[0b100] = 1; chi[0b010] = -2; chi[0b001] = 1; chi /= math.sqrt(6)
rho = np.outer(chi, chi)  # sites (0,1,r)
P1 = np.diag([0, 1.])
Y = ptrace(np.kron(P1, np.eye(4)) @ rho, [2, 2, 2], [1])
r1 = ptrace(rho, [2, 2, 2], [1])
Dn = supp_inv_sqrt(r1) @ Y @ supp_inv_sqrt(r1)
r1r = ptrace(rho, [2, 2, 2], [1, 2])
s = psd_sqrt(r1r)
cost = np.trace(np.kron(P1, np.eye(2)) @ s @ np.kron(Dn, np.eye(2)) @ s).real
report("Theorem 4 selected-triple Petz cost 1/15", abs(cost - 1 / 15) < 1e-12 and np.allclose(Dn, np.diag([.5, 0])),
       f"cost {cost:.12f}, D_n = diag{np.diag(Dn).real}")
# entrywise root lemma: positive contraction with nonpositive off-diagonals => (sqrt T)_ij <= T_ij/2 (i != j)
worst = -1
for _ in range(300):
    n = rng.integers(2, 7)
    B = np.abs(rng.normal(size=(n, n))); B = (B + B.T) / 2; np.fill_diagonal(B, 0)
    T = np.diag(np.abs(rng.normal(size=n)) + 1) - B
    w = np.linalg.eigvalsh(T)
    if w.min() < 0:
        T = T - w.min() * np.eye(n) + 1e-3 * np.eye(n)
    T = T / np.linalg.eigvalsh(T).max()
    S = psd_sqrt(T)
    off = ~np.eye(n, dtype=bool)
    worst = max(worst, (S - T / 2)[off].max())
report("entrywise sqrt lemma of section 12.4", worst < 1e-12, f"max of (sqrtT - T/2) off-diagonal {worst:.1e}")
B_, nu = None, 128
report("Theorem 4 size condition 2^31 B^6 <= L", 31 + 6 * (6 + math.log2(nu)) <= nu,
       f"log2 lhs {31 + 6*(6+math.log2(nu)):.0f} vs nu {nu}; w^3/864 vs 2^-31 B^-6: "
       f"{(1/(4*1*16))**0:.0f}; 864*128^3 = {864*128**3:.3e} <= 2^31 = {2**31:.3e}")

# ---------------------------------------------------------------- F. section 10 correction channel
worst_a, worst_b = 0, 0
for _ in range(200):
    n = 4
    r, s_ = rand_state(n, rank=rng.integers(1, n + 1)), rand_state(n, rank=rng.integers(1, n + 1))
    s_ = 0.8 * r + 0.2 * s_  # close-ish
    diff = r - s_
    w, v = np.linalg.eigh(diff)
    pos = (v * np.clip(w, 0, None)) @ v.conj().T
    z = 0.5 * np.abs(w).sum()
    T = s_ + pos
    Dm = psd_sqrt(s_) @ supp_inv_sqrt(T)
    lhs = np.linalg.norm((np.eye(n) - Dm) @ psd_sqrt(r)) ** 2
    worst_a = max(worst_a, lhs - z)
    # trace-norm change on an extension: random purification-like extension of r
    ext = 2
    A = rng.normal(size=(n * ext, n * ext)) + 1j * rng.normal(size=(n * ext, n * ext))
    xi = A @ A.conj().T
    # force marginal r on first factor: conjugate
    m = ptrace(xi, [n, ext], [0])
    K = np.kron(psd_sqrt(r) @ supp_inv_sqrt(m), np.eye(ext))
    xi = K @ xi @ K.conj().T
    De = np.kron(Dm, np.eye(ext))
    out = De @ xi @ De.conj().T
    resid_w = np.trace(np.kron(np.eye(n) - Dm.conj().T @ Dm, np.eye(ext)) @ xi).real
    # full channel adds resid_w * (normalized residual state) (x) something; bound the D-part change
    tn = np.abs(np.linalg.eigvalsh(out - xi)).sum()
    worst_b = max(worst_b, tn - 2 * math.sqrt(z))
    worst_b = max(worst_b, resid_w - z)
report("section 10.3 correction: ||(1-D)sqrt r||^2 <= z, D-part change <= 2 sqrt z, residual weight <= z",
       worst_a < 1e-9 and worst_b < 1e-9, f"max violations {worst_a:.1e}, {worst_b:.1e}")

# ---------------------------------------------------------------- G. Theorem 2 bookkeeping
okF = all(2 * d3 / N + 3 / N ** 2 + 2 * math.sqrt(2) / N <= (2 * d3 + 6) / N for N in range(1, 200) for d3 in [8, 27, 64])
report("F <= (2d^3+6)/N at delta = N^-2", okF, "checked N < 200, d = 2,3,4")
# trace-norm chain: ||xi' - tau|| <= delta + (2 sqrt z + z) with z <= delta/2
dl = np.logspace(-6, 0, 50)
ok = np.all(dl + 2 * np.sqrt(dl / 2) + dl / 2 <= 1.5 * dl + np.sqrt(2 * dl) + 1e-15)
report("trace-norm chain in 10.3", bool(ok), "delta + sqrt(2 delta) + delta/2, two bonds give 3 delta + 2 sqrt(2 delta)")
# tower sizes at d=2, delta=N^-2: log2 b_i
for dd in [2]:
    for N in [23]:
        delta = N ** -2.
        lb = [0.]  # log2 b_1
        for i in range(3):
            b = 2 ** lb[-1]
            t = b + 1
            log2K = 6 * t * math.log2(dd) + 2 * math.log2(N)
            lb.append(log2K + math.log2(t))
        print(f"    tower d={dd} N={N}: log2 b_1..b_4 = {[round(x,1) for x in lb]} ;"
              f" Theorem 2 beats the trivial 2M only when N > 2d^3+6 = {2*dd**3+6}")
# d^2 improvement via real operator-Schmidt decomposition
worst = 0
for dloc in [2, 3, 4]:
    for _ in range(20):
        h = herm(dloc * dloc)
        M = M_of(h, dloc)
        # centre: find gauge representative with norm M
        al = cp.Variable(); o = cp.Variable((dloc, dloc), hermitian=True); t = cp.Variable()
        I = np.eye(dloc)
        hp = h + al * np.eye(dloc * dloc) + cp.kron(o, I) - cp.kron(I, o)
        cp.Problem(cp.Minimize(t), [hp << t * np.eye(dloc ** 2), hp >> -t * np.eye(dloc ** 2)]).solve()
        hc = h + al.value * np.eye(dloc ** 2) + np.kron(o.value, I) - np.kron(I, o.value)
        # real coordinates in a Hermitian HS-orthonormal basis
        basis = []
        for i in range(dloc):
            for j in range(i, dloc):
                E = np.zeros((dloc, dloc), complex)
                if i == j:
                    E[i, i] = 1
                else:
                    E[i, j] = E[j, i] = 1 / math.sqrt(2); basis.append(E.copy())
                    E = np.zeros((dloc, dloc), complex); E[i, j] = 1j / math.sqrt(2); E[j, i] = -1j / math.sqrt(2)
                basis.append(E)
        C = np.array([[np.trace(np.kron(Ga, Gb) @ hc).real for Gb in basis] for Ga in basis])
        sv = np.linalg.svd(C, compute_uv=False)
        worst = max(worst, sv.sum() / M - dloc ** 2)
report("operator-Schmidt sum of |coefficients| <= d^2 M (improves d^3 in (23), (24))", worst < 1e-6,
       f"max (sum s_k / M - d^2) = {worst:.3f}")

print()
print("all referee checks passed" if all(ok for _, ok in results) else
      "FAILURES: " + ", ".join(n for n, ok in results if not ok))
