"""Numerical checks for ANALYTIC.md (numpy only).

C1  valley/residue duality: e(k0+2pi j/m) is the DFT of the residue components.
C2  exact period-m parents: momentum content of the L+1 ground space, and first-order
    splitting of it by the one-body hop V=sum_j (b+_{j+1} b_j + h.c.).
C3  symmetry check: parent (J,b) has no common invariant axis; counterexample chain
    a(XX-YY)+cZZ+hZ has an exact k->k+pi map in its odd-parity sector.
C4  enumeration of momentum-matched two-body valley-converting processes and naive
    Tonks dimensions.
Writes checks.json next to this file.
"""
import itertools, json, os
import numpy as np

out = {}
rng = np.random.default_rng(1)

# ---------------- C1
def c1():
    res = {}
    for m in (3, 4, 5, 6):
        R = 7
        c = rng.normal(size=2 * R + 1) + 1j * rng.normal(size=2 * R + 1)
        rs = np.arange(-R, R + 1)
        c = 0.5 * (c + np.conj(c[::-1]))          # Hermitian: c_{-r}=c_r^*
        e = lambda k: np.real(np.sum(c * np.exp(-1j * k * rs)))
        k0 = rng.uniform(0, 2 * np.pi)
        ea = [np.sum(c[(rs % m) == a] * np.exp(-1j * k0 * rs[(rs % m) == a])) for a in range(m)]
        val = [e(k0 + 2 * np.pi * j / m) for j in range(m)]
        dft = [np.real(sum(np.exp(-2j * np.pi * j * a / m) * ea[a] for a in range(m))) for j in range(m)]
        herm = max(abs(ea[(-a) % m] - np.conj(ea[a])) for a in range(m))
        cm = c.copy(); cm[(rs % m) != 0] = 0
        em = lambda k: np.real(np.sum(cm * np.exp(-1j * k * rs)))
        per = max(abs(em(k) - em(k + 2 * np.pi / m)) for k in np.linspace(0, 6, 50))
        res[m] = dict(dft_err=float(max(abs(np.array(val) - dft))), herm_err=float(herm),
                      residue_only_period_err=float(per))
    return res

# ---------------- many-body helpers
def kron_list(ops):
    M = ops[0]
    for o in ops[1:]:
        M = np.kron(M, o)
    return M

def two_site(L, op2, j):
    """op2 (4x4) on sites j,j+1 mod L, site 0 = most significant."""
    d = 2
    if j < L - 1:
        return kron_list([np.eye(d ** j), op2, np.eye(d ** (L - j - 2))]) if L - j - 2 >= 0 else None
    # wrap: sites L-1 and 0. Use permutation.
    P = translation(L)
    # T maps site i -> i+1. op on (L-1,0) = T op_(L-2,L-1) T^-1
    return P @ two_site(L, op2, L - 2) @ P.T

_Tcache = {}
def translation(L):
    if L in _Tcache:
        return _Tcache[L]
    D = 2 ** L
    P = np.zeros((D, D))
    for s in range(D):
        bits = [(s >> (L - 1 - i)) & 1 for i in range(L)]
        nb = [bits[(i - 1) % L] for i in range(L)]        # content of site i moves to i+1
        t = 0
        for b in nb:
            t = 2 * t + b
        P[t, s] = 1
    _Tcache[L] = P
    return P

def number_op(L):
    D = 2 ** L
    return np.array([bin(s).count('1') for s in range(D)], float)

def parent_bond(q, r):
    psi = np.array([q * r * r, -r, r, 1.0])   # basis |00>,|01>,|10>,|11>, 1 = particle
    return np.outer(psi, psi)

def c2():
    res = {}
    sp = np.array([[0, 0], [1, 0]], float)   # b^dagger = |1><0|
    hop = np.kron(sp, sp.T) + np.kron(sp.T, sp)  # b+_j b_{j+1} + h.c.
    for (m, q, L) in ((4, 1.0, 8), (3, 3.0, 9), (4, 1.0, 12), (3, 3.0, 12)):
        M = L // m
        T = translation(L)
        Nd = number_op(L)
        V = sum(two_site(L, hop, j) for j in range(L))
        entry = {}
        for r in (0.2, 0.1, 0.05):
            H = sum(two_site(L, parent_bond(q, r), j) for j in range(L))
            w, U = np.linalg.eigh(H)
            Q = U[:, :L + 1]; gap_ratio = float(w[L + 1] / max(abs(w[L]), 1e-300))
            dim = Q.shape[1]
            Tq = Q.T @ T @ Q
            kw, kv = np.linalg.eig(Tq)
            ks = np.round(np.angle(kw) / (2 * np.pi / m)).astype(int) % m
            mult = {int(s): int(np.sum(ks == s)) for s in range(m)}
            # per momentum sector: diagonalize P N P (approximate particle number, exact integers at r->0),
            # then take the 1x1 first-order shift <V> in each (K, N) block.
            table = {}
            for s in range(m):
                B = Q.astype(complex) @ kv[:, ks == s]
                B, _ = np.linalg.qr(B)
                nv, nvec = np.linalg.eigh(B.conj().T @ (Nd[:, None] * B))
                C = B @ nvec
                Vd = np.real(np.einsum('ia,ia->a', C.conj(), V @ C))
                table[s] = [(round(float(a), 4), float(v)) for a, v in zip(nv, Vd)]
            byN = {}
            for s in range(m):
                for (n, v) in table[s]:
                    byN.setdefault(int(round(n)), {})[s] = v
            spreads = {n: float(max(d.values()) - min(d.values())) for n, d in byN.items() if len(d) == m}
            entry[r] = dict(dim=dim, null_max=float(abs(w[L])), next_eig=float(w[L + 1]), L_plus_1=L + 1, momentum_multiplicity=mult,
                            PNP_eigs={s: [t[0] for t in table[s]] for s in range(m)},
                            first_order_V_by_N_and_K=byN,
                            N1_free_dispersion={s: 2 * np.cos(2 * np.pi * s / m) for s in range(m)},
                            label_spread_by_N=spreads)
        res[f"m{m}_L{L}"] = entry
    return res

# ---------------- C3
X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1.]).astype(complex)
paulis = [X, Y, Z]
def pauli_data(h2):
    """Two-body matrix J_ab and total onsite field b_a per site of a translation-invariant bond."""
    J = np.array([[np.real(np.trace(h2 @ np.kron(A, B))) / 4 for B in paulis] for A in paulis])
    b = np.array([np.real(np.trace(h2 @ np.kron(A, np.eye(2))) + np.trace(h2 @ np.kron(np.eye(2), A))) / 4 for A in paulis])
    return J, b

def common_axis_residual(J, b):
    """min over unit n of |J n x n|+|J^T n x n|+|b x n| (zero iff common invariant axis)."""
    th, ph = np.meshgrid(np.linspace(0, np.pi, 721), np.linspace(0, 2 * np.pi, 1441))
    n = np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], -1).reshape(-1, 3)
    v = (np.linalg.norm(np.cross(n @ J.T, n), axis=1) + np.linalg.norm(np.cross(n @ J, n), axis=1)
         + np.linalg.norm(np.cross(np.broadcast_to(b, n.shape), n), axis=1))
    return float(v.min())

def c3():
    res = {}
    for q in (1.0, 3.0):
        for r in (0.1, 0.3):
            # Pauli convention: n = (1-Z)/2 so the particle |1> is Z=-1; that is a basis choice only.
            J, b = pauli_data(parent_bond(q, r).astype(complex))
            res[f"parent_q{q}_r{r}"] = dict(J=J.round(6).tolist(), b=b.round(6).tolist(),
                                            common_axis_residual=float(common_axis_residual(J, b)))
    # counterexample: H = sum a(XX-YY)+cZZ+hZ ; W = prod_j exp(-i(pi/4+j pi/2)Z_j) commutes, k->k+pi on odd parity
    a, c, h, L = 1.0, 0.37, 0.23, 8
    h2 = a * (np.kron(X, X) - np.kron(Y, Y)) + c * np.kron(Z, Z) + h * np.kron(Z, np.eye(2))
    H = sum(two_site(L, h2, j) for j in range(L))
    T = translation(L)
    par = np.array([(-1) ** bin(s).count('1') for s in range(2 ** L)])
    spectra = {}
    for P in (1, -1):
        idx = np.where(par == P)[0]
        Hs = H[np.ix_(idx, idx)]; Ts = T[np.ix_(idx, idx)]
        # momentum-resolved spectra
        tw, tv = np.linalg.eig(Ts)
        ks = np.round(np.angle(tw) / (2 * np.pi / L)).astype(int) % L
        spec = {}
        for kk in range(L):
            B, _ = np.linalg.qr(tv[:, ks == kk])
            spec[kk] = np.sort(np.linalg.eigvalsh(B.conj().T @ Hs @ B)).round(10)
        spectra[P] = spec
    def d(A, B):
        return float(np.max(np.abs(A - B))) if len(A) == len(B) else float('inf')
    shift_err = {P: max(d(spectra[P][k], spectra[P][(k + L // 2) % L]) for k in range(L)) for P in (1, -1)}
    res["XXmYY_counterexample"] = dict(a=a, c=c, h=h, L=L, max_E_k_minus_E_kplus_pi_odd=shift_err[-1],
                                      max_E_k_minus_E_kplus_pi_even=shift_err[1],
                                      note="L=8: L/2=4 even; shift is pi on parity (-1)^{L/2}*P=-1 sector")
    return res

# ---------------- C4
def c4():
    res = {}
    for m in range(3, 9):
        pairs = sorted({tuple(sorted(p)) for p in itertools.product(range(m), repeat=2)})
        procs = []
        for p1, p2 in itertools.combinations(pairs, 2):
            if (sum(p1) - sum(p2)) % m:
                continue
            n = np.zeros(m, int)
            for j in p1: n[j] -= 1
            for j in p2: n[j] += 1
            procs.append(dict(init=p1, fin=p2, sum_n2=int(np.sum(n * n)), Delta_Tonks=float(np.sum(n * n) / 4)))
        cnt = {}
        for pr in procs:
            cnt[pr["Delta_Tonks"]] = cnt.get(pr["Delta_Tonks"], 0) + 1
        res[m] = dict(n_conversion_channels=len(procs), by_Delta=cnt,
                      examples=procs[:4])
    return res

out["C1_valley_residue_dft"] = c1()
out["C3_symmetry"] = c3()
out["C4_two_body_processes"] = c4()
out["C2_parent_ground_space"] = c2()

def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    return o

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "checks.json"), "w") as f:
    json.dump(clean(out), f, indent=1)
print(json.dumps(clean(out["C1_valley_residue_dft"])), json.dumps(clean(out["C3_symmetry"]))); print({m: (v["n_conversion_channels"], v["by_Delta"]) for m, v in out["C4_two_body_processes"].items()})
for key, e in out["C2_parent_ground_space"].items():
    for r, d in e.items():
        print(key, r, d["dim"], d["L_plus_1"], d["momentum_multiplicity"], "PNP", d["PNP_eigs"])
        print("   N=1 <V>:", {s: round(v, 5) for s, v in d["first_order_V_by_N_and_K"].get(1, {}).items()},
              " label spread by N:", {n: float("%.3g" % v) for n, v in d["label_spread_by_N"].items()})
