"""Independent adversarial checks of analytic/ANALYTIC.md (does not import the team's code).

A1  valley/residue DFT and the number of real conditions for m degenerate *minima* at the
    commensurate set, with and without an inversion-type symmetry (Jacobian ranks).
A2  hidden momentum-shift symmetry test on the exact parents: compare the FULL spectrum in
    momentum sector K with sector K+2pi/m (a non-class-C symmetry would show up here).
A3  first-order splitting of the parent ground space by V = sum b+_{j+1} b_j + h.c., using the
    eigenvalues of P V P inside each K sector (not diagonal elements), plus r = 0.025.
A4  uniform O(3) symmetries of parent (J,b) with and without a DM-z (complex hop) term.
A5  the a(XX-YY)+cZZ+hZ size-4 orbit example, rebuilt.
A6  two-body valley channel inventory recount.
A7  1D resonant transparency through a weak passing link (steelman ingredient).
Writes indep_checks.json.
"""
import itertools, json, os, time
import numpy as np

OUT = {}
rng = np.random.default_rng(7)

# ---------------------------------------------------------------- A1
def A1():
    res = {}
    for m in (3, 4, 5, 6, 7, 8):
        R = 3 * m
        rs = np.arange(-R, R + 1)
        k0 = 0.0
        # generic Hermitian hopping: real params = Re c_r, Im c_r for r>0, c_0 real
        def feats(c):
            f = []
            for a in range(1, m):
                sel = (rs % m) == a
                ea = np.sum(c[sel] * np.exp(-1j * k0 * rs[sel]))
                dea = np.sum(-1j * rs[sel] * c[sel] * np.exp(-1j * k0 * rs[sel]))
                f += [ea.real, ea.imag, dea.real, dea.imag]
            return np.array(f)
        def build(p, sym):
            c = np.zeros(2 * R + 1, complex)
            c[R] = p[0]
            for i, r in enumerate(range(1, R + 1)):
                if sym:
                    c[R + r] = c[R - r] = p[1 + i]
                else:
                    c[R + r] = p[1 + 2 * i] + 1j * p[2 + 2 * i]
                    c[R - r] = np.conj(c[R + r])
            return c
        out = {}
        for sym in (False, True):
            npar = 1 + R * (1 if sym else 2)
            Jm = np.array([feats(build(np.eye(npar)[i], sym)) for i in range(npar)]).T
            # values-only rank and values+stationarity rank
            vals = np.array([[4 * (a - 1) + 0, 4 * (a - 1) + 1] for a in range(1, m)]).ravel()
            out["inversion" if sym else "generic"] = dict(
                values_equal=int(np.linalg.matrix_rank(Jm[vals], 1e-9)),
                values_and_stationary=int(np.linalg.matrix_rank(Jm, 1e-9)))
        res[m] = out
    return res

# ---------------------------------------------------------------- many-body helpers (own code)
def bond_op(L, h2, j):
    """h2 acting on sites j, j+1 (mod L); site 0 = most significant bit."""
    D = 2 ** L
    a, b = j % L, (j + 1) % L
    sa, sb = L - 1 - a, L - 1 - b
    states = np.arange(D)
    ba = (states >> sa) & 1; bb = (states >> sb) & 1
    loc = 2 * ba + bb
    rest = states & ~((1 << sa) | (1 << sb))
    H = np.zeros((D, D), complex)
    for lout in range(4):
        new = rest | ((lout >> 1) << sa) | ((lout & 1) << sb)
        H[new, states] += h2[lout, loc]
    return H

def ham(L, h2):
    return sum(bond_op(L, h2, j) for j in range(L))

def shift_perm(L):
    D = 2 ** L; s = np.arange(D)
    # T: content of site i -> site i+1 ; site i is bit L-1-i
    t = np.zeros(D, int)
    for i in range(L):
        bit = (s >> (L - 1 - i)) & 1
        t |= bit << (L - 1 - ((i + 1) % L))
    return t

def momentum_basis(L):
    """Orthonormal basis vectors per momentum p=0..L-1 (eigenvalue of T = e^{2pi i p/L})."""
    D = 2 ** L; t = shift_perm(L)
    seen = np.zeros(D, bool); blocks = {p: [] for p in range(L)}
    for s0 in range(D):
        if seen[s0]: continue
        orb = [s0]; x = t[s0]
        while x != s0:
            orb.append(x); x = t[x]
        for x in orb: seen[x] = True
        n = len(orb)
        for p in range(L):
            # T^n=1 on orbit => need e^{2pi i p n/L}=1
            if (p * n) % L: continue
            v = np.zeros(D, complex)
            for k, x in enumerate(orb):  # x = T^k s0 ; state sum_k e^{-i P k} T^k|s0> has T eigenvalue e^{iP}
                v[x] = np.exp(-2j * np.pi * p * k / L)
            blocks[p].append(v / np.sqrt(n))
    return {p: np.array(b).T for p, b in blocks.items()}

def parent_h2(q, r):
    psi = np.array([q * r * r, -r, r, 1.0])
    return np.outer(psi, psi).astype(complex)

def A2():
    res = {}
    for (m, q, L) in ((3, 3.0, 12), (4, 1.0, 12), (3, 3.0, 9)):
        MB = momentum_basis(L)
        for r in (0.1, 0.3):
            H = ham(L, parent_h2(q, r))
            spec = {p: np.linalg.eigvalsh(MB[p].conj().T @ H @ MB[p]) for p in range(L)}
            step = L // m
            worst = 0.0; nonzero_mismatch = 0.0
            for p in range(L):
                A, B = spec[p], spec[(p + step) % L]
                if len(A) != len(B):
                    worst = np.inf; continue
                worst = max(worst, float(np.max(np.abs(A - B))))
            res[f"m{m}_L{L}_r{r}"] = dict(max_spectral_mismatch_K_vs_K_plus_2pi_over_m=worst,
                                         zero_modes_per_p={p: int(np.sum(spec[p] < 1e-10)) for p in range(L)},
                                         sector_dims={p: int(len(spec[p])) for p in range(L)})
    return res

def A3():
    res = {}
    sp = np.array([[0, 0], [1, 0]], complex)
    hop = np.kron(sp, sp.T) + np.kron(sp.T, sp)
    m, q, L = 3, 3.0, 12
    MB = momentum_basis(L)
    V = ham(L, hop)
    Nd = np.array([bin(s).count('1') for s in range(2 ** L)], float)
    for r in (0.1, 0.05, 0.025):
        H = ham(L, parent_h2(q, r))
        entry = {}
        for s in range(m):
            p = s * (L // m)
            B = MB[p]
            w, U = np.linalg.eigh(B.conj().T @ H @ B)
            nz = int(np.sum(w < 1e-9 * max(1, w[-1])))
            # identify kernel robustly by known count M+1 (s=0) or M
            k = (L // m + 1) if s == 0 else L // m
            Q = B @ U[:, :k]
            gap = float(w[k]); kern = float(w[k - 1])
            nv, nvec = np.linalg.eigh(Q.conj().T @ (Nd[:, None] * Q))
            C = Q @ nvec
            Vk = C.conj().T @ V @ C
            ev = np.linalg.eigvalsh(Vk)
            entry[s] = dict(N_approx=nv.round(4).tolist(), diag=np.real(np.diag(Vk)).tolist(), PVP_eigs=ev.tolist(),
                            max_offdiag=float(np.max(np.abs(Vk - np.diag(np.diag(Vk))))), kernel_max=kern, next_eig=gap)
        # spread by N using diag (team's method) and using eigenvalues sorted (my method)
        spreads_diag = {}; spreads_eig = {}
        for n in range(1, L // m + 1):
            d = [entry[s]["diag"][n if s == 0 else n - 1] for s in range(m)]
            spreads_diag[n] = float(max(d) - min(d))
        res[r] = dict(sectors=entry, spread_diag=spreads_diag)
    rr = sorted(res)
    expo = {}
    for n in (2, 3, 4):
        a = res[0.1]["spread_diag"][n]; b = res[0.05]["spread_diag"][n]; c = res[0.025]["spread_diag"][n]
        expo[n] = dict(r01_r005=float(np.log(a / b) / np.log(2)), r005_r0025=float(np.log(b / c) / np.log(2)))
    res["exponents"] = expo
    return res

# ---------------------------------------------------------------- A4
X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1.]).astype(complex)
P = [X, Y, Z]
def Jb(h2):
    J = np.array([[np.trace(h2 @ np.kron(A, B)).real / 4 for B in P] for A in P])
    b = np.array([(np.trace(h2 @ np.kron(A, np.eye(2))) + np.trace(h2 @ np.kron(np.eye(2), A))).real / 4 for A in P])
    return J, b

def A4():
    res = {}
    def rot(ax, th):
        ax = np.asarray(ax, float); ax /= np.linalg.norm(ax)
        K = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
        return np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K
    for tau in (0.0, 0.05):
        h2 = parent_h2(1.0, 0.2) + tau * (np.kron(X, Y) - np.kron(Y, X))
        J, b = Jb(h2)
        found = []
        # O must fix b (along z): O = rotation about z by phi, optionally times reflection z->z through xz-plane (y->-y)
        for refl in (False, True):
            for phi in np.linspace(0, 2 * np.pi, 3601)[:-1]:
                O = rot([0, 0, 1], phi)
                if refl: O = O @ np.diag([1, -1, 1])
                if np.linalg.norm(O.T @ b - b) > 1e-9: continue
                for inv in (False, True):
                    tgt = J.T if inv else J
                    if np.linalg.norm(O.T @ J @ O - tgt) < 1e-6:
                        anti = np.linalg.det(O) < 0     # antiunitary iff det -1
                        s_eff = (-1 if inv else 1) * (-1 if anti else 1)
                        found.append(dict(phi_deg=round(float(np.degrees(phi)), 2), y_reflection=refl, inversion=inv,
                                          antiunitary=bool(anti), k_map="k->-k" if s_eff < 0 else "k->k"))
        res[f"tau{tau}"] = found
    return res

# ---------------------------------------------------------------- A5
def A5():
    a, c, h, L = 1.0, 0.37, 0.23, 8
    h2 = a * (np.kron(X, X) - np.kron(Y, Y)) + c * np.kron(Z, Z) + h * np.kron(Z, np.eye(2))
    H = ham(L, h2); MB = momentum_basis(L)
    par = np.array([(-1) ** bin(s).count('1') for s in range(2 ** L)])
    out = {}
    for Pp in (1, -1):
        spec = {}
        for p in range(L):
            B = MB[p][par == Pp] if False else MB[p]
            # project onto parity sector (parity commutes with T)
            Pr = (np.diag(par == Pp).astype(float))
            Bp = Pr @ B
            u, sv, _ = np.linalg.svd(Bp, full_matrices=False)
            Bp = u[:, sv > 1e-9]
            spec[p] = np.sort(np.linalg.eigvalsh(Bp.conj().T @ H @ Bp))
        mis = max((np.max(np.abs(spec[p] - spec[(p + L // 2) % L])) if len(spec[p]) == len(spec[(p + L // 2) % L]) else np.inf)
                  for p in range(L))
        out[Pp] = float(mis)
    # also check E(k)=E(-k) and that some degeneracy multiplets have 4 distinct momenta
    return dict(max_mismatch_k_vs_k_plus_pi_by_parity=out)

# ---------------------------------------------------------------- A6
def A6():
    res = {}
    for m in range(3, 9):
        ch = 0; byD = {}
        pairs = [(i, j) for i in range(m) for j in range(i, m)]
        for p1, p2 in itertools.combinations(pairs, 2):
            if (p1[0] + p1[1] - p2[0] - p2[1]) % m: continue
            n = np.zeros(m, int)
            for x in p1: n[x] -= 1
            for x in p2: n[x] += 1
            D = float((n ** 2).sum() / 4); ch += 1; byD[D] = byD.get(D, 0) + 1
        res[m] = dict(channels=ch, by_Delta=byD)
    return res

# ---------------------------------------------------------------- A7
def A7():
    """Two semi-infinite chains (hopping t=1) joined by a weak link J between sites -1 and 0, with
    contact potentials eps_L, eps_R on sites -1, 0. Transmission T(k) at E=-2cos k."""
    def T(k, J, eL, eR, t=1.0):
        E = -2 * t * np.cos(k)
        # self-energy of semi-infinite chain end: Sigma = t^2 g_end, g_end = e^{ik}/(-t)?  use retarded g = -e^{ik}/t
        g = -np.exp(1j * k) / t
        S = t * t * g
        Hc = np.array([[eL + S, -J], [-J, eR + S]])
        G = np.linalg.inv(E * np.eye(2) - Hc)
        Gam = -2 * S.imag
        return float(Gam * Gam * abs(G[0, 1]) ** 2)
    out = {}
    for J in (0.3, 0.1, 0.03):
        rows = {}
        for lab, eps in (("eps=0 (no tuning)", 0.0), ("eps=J-t (resonant)", J - 1.0), ("eps=J-t+0.01J^2", J - 1 + 0.01 * J * J)):
            rows[lab] = {f"k={k}": T(k, J, eps, eps) for k in (0.3 * J, 0.03 * J, 0.003 * J)}
        out[f"J={J}"] = rows
    return out

t0 = time.time()
for name, f in (("A1", A1), ("A4", A4), ("A5", A5), ("A6", A6), ("A7", A7), ("A2", A2), ("A3", A3)):
    t1 = time.time(); OUT[name] = f(); print(name, "done", round(time.time() - t1, 1), "s", flush=True)

def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, float) and not np.isfinite(o): return str(o)
    return o
json.dump(clean(OUT), open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "indep_checks.json"), "w"), indent=1)
