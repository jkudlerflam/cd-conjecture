"""Exact-diagonalization checks of the lattice identities E1-E7 of README section 1 on small rings.

Usage: python3 ed_identities.py          (about 2 minutes on 6 threads)
Writes ed_identities.json.  Every number printed as "err" should be at rounding level.
"""
import os
for v in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "6")
import json
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import minimize

rng = np.random.default_rng(20261203)

# ------------------------------------------------------------------ bonds
sx = np.array([[0, 1], [1, 0]]) / 2; sy = np.array([[0, -1j], [1j, 0]]) / 2; sz = np.diag([0.5, -0.5]); I2 = np.eye(2)

def xxz(D, J=1.0):
    return J * (np.kron(sx, sx) + np.kron(sy, sy).real + D * np.kron(sz, sz))

def xxz_dm(D, dm):
    return xxz(D) + dm * (np.kron(sx, sy) - np.kron(sy, sx))          # complex Hermitian, not reflection symmetric

def su_swap(d):
    P = np.zeros((d * d, d * d))
    for a in range(d):
        for b in range(d):
            P[a * d + b, b * d + a] = 1
    return P

def random_bond(d, real=False):
    A = rng.normal(size=(d * d, d * d)) + (0 if real else 1j) * rng.normal(size=(d * d, d * d))
    return (A + A.conj().T) / 2

def stack(h1, d1, h2, d2):
    """Bond of two decoupled chains on C^{d1} (x) C^{d2} per site: h1 (x) 1 + 1 (x) h2, site ordering (a1 b1)(a2 b2)."""
    d = d1 * d2
    H = np.zeros((d, d, d, d), dtype=complex)        # indices (s1, s2; s1', s2') with s = a*d2 + b
    h1t = h1.reshape(d1, d1, d1, d1); h2t = h2.reshape(d2, d2, d2, d2)
    T = np.einsum('acef,bg,dh->abcdegfh', h1t, np.eye(d2), np.eye(d2)) + np.einsum('bdgh,ae,cf->abcdegfh', h2t, np.eye(d1), np.eye(d1))
    # T indices: a b c d ; e g f h  = (a,b)=site1 out, (c,d)=site2 out, (e,g)=site1 in, (f,h)=site2 in
    return T.reshape(d * d, d * d)

# ------------------------------------------------------------------ operators on (C^d)^n
def place(h, i, j, n, d):
    """Sparse two-site operator h (acting on ordered pair (i, j), i != j) on n sites."""
    ht = h.reshape(d, d, d, d)
    # operator-Schmidt decomposition h = sum_a A_a (x) B_a
    mat = ht.transpose(0, 2, 1, 3).reshape(d * d, d * d)
    U, s, Vh = np.linalg.svd(mat)
    out = None
    for a in range(len(s)):
        if s[a] < 1e-14:
            continue
        A = (U[:, a] * s[a]).reshape(d, d); B = Vh[a].reshape(d, d)
        ops = [sp.identity(d, format='csr')] * n
        ops = list(ops); ops[i] = sp.csr_matrix(A); ops[j] = sp.csr_matrix(B)
        term = ops[0]
        for o in ops[1:]:
            term = sp.kron(term, o, format='csr')
        out = term if out is None else out + term
    return out

def ring(h, n, d):
    return sum(place(h, x, (x + 1) % n, n, d) for x in range(n))

def translation_perm(n, d):
    """perm such that (T psi)[perm] = psi : T moves the content of site x to site x+1 (mod n)."""
    idx = np.arange(d ** n)
    digits = [(idx // d ** (n - 1 - x)) % d for x in range(n)]            # site 0 is the most significant digit
    new = sum(digits[x] * d ** (n - 1 - ((x + 1) % n)) for x in range(n))
    return new

def apply_T(psi, perm, r=1):
    out = psi
    for _ in range(r):
        new = np.empty_like(out); new[perm] = out; out = new
    return out

def half_spread(h):
    e = np.linalg.eigvalsh(h); return (e[-1] - e[0]) / 2

def gauge_M(h, d):
    """Gauge-optimized half-spread (smoothed minimization, then polish); method as in contrib/fable_bound_freefermion/gauge_M.py."""
    basis = []
    for i in range(d):
        for j in range(i, d):
            if i == j and i < d - 1:
                E = np.zeros((d, d), dtype=complex); E[i, i] = 1; E[d - 1, d - 1] = -1; basis.append(E)
            elif i != j:
                E = np.zeros((d, d), dtype=complex); E[i, j] = E[j, i] = 1; basis.append(E)
                E = np.zeros((d, d), dtype=complex); E[i, j] = -1j; E[j, i] = 1j; basis.append(E)
    G = np.array([np.kron(b, np.eye(d)) - np.kron(np.eye(d), b) for b in basis])
    f = lambda x: half_spread(h + np.tensordot(x, G, axes=1))
    def fs(x, beta):
        e = np.linalg.eigvalsh(h + np.tensordot(x, G, axes=1))
        return (e.max() + np.log(np.exp(beta * (e - e.max())).sum()) / beta - e.min() + np.log(np.exp(-beta * (e - e.min())).sum()) / beta) / 2
    x = np.zeros(len(G))
    for beta in (2.0, 8.0, 32.0, 128.0):
        x = minimize(fs, x, args=(beta,), method="BFGS").x
    r = minimize(f, x, method="Nelder-Mead", options={"maxiter": 20000, "xatol": 1e-11, "fatol": 1e-13})
    return min(r.fun, f(x), f(np.zeros(len(G))))

def purity(psi, r, n, d):
    if r == 0 or r == n:
        return 1.0
    m = psi.reshape(d ** r, d ** (n - r))
    rho = m @ m.conj().T
    return float(np.real(np.sum(rho * rho.T)))            # tr rho^2 = sum_ij rho_ij rho_ji

# ------------------------------------------------------------------ the checks
def run(name, h, d, L, full=True, real_or_reflection=True):
    res = dict(name=name, d=d, L=L)
    n2 = 2 * L
    HL = ring(h, L, d)
    eL, vL = np.linalg.eigh(HL.toarray())
    EL = eL[0]
    deg = int(np.sum(eL - EL < 1e-9))
    permL = translation_perm(L, d)
    if deg == 1:
        psi = vL[:, 0]
    else:                                                 # pick a translation eigenvector in the ground space
        G = vL[:, :deg]
        TG = np.array([apply_T(G[:, a], permL) for a in range(deg)]).T
        w, u = np.linalg.eig(G.conj().T @ TG)
        psi = G @ u[:, np.argmin(np.abs(np.angle(w)))]
        psi /= np.linalg.norm(psi)
    kap = np.angle(np.vdot(psi, apply_T(psi, permL)))     # T psi = e^{i kap} psi
    res.update(E_L=EL, deg=deg, kappa_momentum=kap)
    Om = np.kron(psi, psi)

    # E1: twisted two-copy Hamiltonian = 2L ring
    H2 = ring(h, n2, d)
    A = lambda x: x; B = lambda x: x + L
    H0 = sum(place(h, A(x), A((x + 1) % L), n2, d) + place(h, B(x), B((x + 1) % L), n2, d) for x in range(L))
    V = (place(h, A(L - 1), B(0), n2, d) + place(h, B(L - 1), A(0), n2, d)
         - place(h, A(L - 1), A(0), n2, d) - place(h, B(L - 1), B(0), n2, d))
    res["E1_err"] = float(abs(H0 + V - H2).max())
    res["H0_eigen_err"] = float(np.linalg.norm(H0 @ Om - 2 * EL * Om))

    # E2: seam energy
    q = float(np.real(np.vdot(Om, H2 @ Om)) - 2 * EL)
    m = psi.reshape(d * d, -1) if L > 2 else psi.reshape(d * d, 1)
    rho2 = m @ m.conj().T
    r4 = rho2.reshape(d, d, d, d)
    s1 = np.einsum('abcb->ac', r4); s2 = np.einsum('abac->bc', r4)
    b = float(np.real(np.trace(h @ np.kron(s1, s2))))
    X = np.kron(s1, s2) - rho2
    tn = float(np.abs(np.linalg.eigvalsh(X)).sum())
    ent = lambda r: float(-sum(x * np.log(x) for x in np.linalg.eigvalsh(r) if x > 1e-14))
    I12 = ent(s1) + ent(s2) - ent(rho2)
    M = gauge_M(h, d)
    o = rng.normal(size=(d, d)); o = o + o.T
    hg = h + 0.37 * np.eye(d * d) + np.kron(o, np.eye(d)) - np.kron(np.eye(d), o)
    Vg = (place(hg, A(L - 1), B(0), n2, d) + place(hg, B(L - 1), A(0), n2, d)
          - place(hg, A(L - 1), A(0), n2, d) - place(hg, B(L - 1), B(0), n2, d))
    res.update(q=q, E2_err=abs(q - 2 * (b - EL / L)), M=M, q_over_4M=q / (4 * M), tracenorm=tn, I12=I12,
               hoelder_ok=bool(q <= 2 * M * tn + 1e-7), pinsker_ok=bool(tn <= np.sqrt(2 * I12) + 1e-9),
               V_gauge_err=float(abs(V - Vg).max()))
    if d ** n2 <= 4096:
        res["normV_over_4M"] = float(np.abs(np.linalg.eigvalsh(V.toarray())).max() / (4 * M))

    # E3: purities = translation overlaps of the seam state
    perm2 = translation_perm(n2, d)
    pur = np.array([purity(psi, r, L, d) for r in range(L)])
    Gr = []; Kr = []
    phi = Om.copy()
    HOm = H2 @ Om - 2 * EL * Om
    for r in range(L):
        Gr.append(np.vdot(Om, phi)); Kr.append(np.vdot(HOm, phi))
        phi = apply_T(phi, perm2)
    Gr = np.array(Gr); Kr = np.array(Kr)
    ph = np.exp(2j * kap * np.arange(L))                  # <Omega|T^r|Omega> = e^{2 i kap r} Tr rho_r^2  (T psi = e^{i kap} psi)
    res["E3_err"] = float(np.abs(Gr - ph * pur).max())
    res["TL_is_swap_err"] = float(np.linalg.norm(apply_T(Om, perm2, L) - Om))

    # E4: energy matrix of translated seams.  Re K(r) = q delta_r ; K(r) = q delta_r for real or reflection-symmetric bonds
    Kc = Kr * np.conj(ph)
    res["E4_re_err"] = float(max(abs(Kc[0] - q), np.abs(Kc[1:].real).max()))
    res["E4_im_max"] = float(np.abs(Kc[1:].imag).max())
    ks = 2 * np.pi * np.arange(L) / L
    wk = np.array([np.real(np.sum(Gr * np.conj(ph) * np.exp(-1j * k * np.arange(L)))) / L for k in ks])
    m1 = np.array([np.real(np.sum(Kc * np.exp(-1j * k * np.arange(L)))) / L for k in ks])
    res.update(w_k=wk.tolist(), wk_min=float(wk.min()), wk_sum_err=abs(wk.sum() - 1), m1_times_L_over_q=(m1 * L / q).tolist())
    res["E4_pair_err"] = float(max(abs(m1[j] + m1[(-j) % L] - 2 * q / L) for j in range(L)))

    # E6: moments
    VOm = V @ Om
    res["E6_m2_err"] = float(abs(np.vdot(HOm, HOm).real - np.vdot(VOm, VOm).real))
    res["m2_over_16M2"] = float(np.vdot(VOm, VOm).real / (16 * M * M))

    # E5/E6/E7: spectrum of the 2L ring
    S_L = float(pur.sum())
    if full:
        e2, v2 = np.linalg.eigh(H2.toarray())
        E2L = e2[0]; D = E2L - 2 * EL
        amp = v2.conj().T @ Om
        pn = np.abs(amp) ** 2; om = e2 - 2 * EL
        g2 = int(np.sum(e2 - E2L < 1e-9)); p0 = float(pn[:g2].sum())
        taus = np.array([0.05, 0.2, 0.5, 1, 2, 4, 8, 16, 32, 64.0])
        F = np.array([np.sum(pn * np.exp(-t * (om - D))) * np.exp(-t * D) for t in taus])
        Phi = -np.log(F); dPhi = np.array([np.sum(pn * om * np.exp(-t * (om - D))) / np.sum(pn * np.exp(-t * (om - D))) for t in taus])
        res.update(E_2L=E2L, D=D, DL_over_M=D * L / M, p0=p0, S_L=S_L, p0_le_w0=bool(p0 <= S_L / L + 1e-12),
                   coherent_bound_q_over_SL=q / S_L,
                   E6_chain_ok=bool(np.all(D <= dPhi + 1e-10) and np.all(dPhi <= Phi / taus + 1e-10) and np.all(Phi / taus <= q + 1e-10)),
                   E6_tail_ok=bool(np.all((dPhi - D) * taus <= -np.log(p0) + 1e-10)),
                   m1_err=float(abs(np.sum(pn * om) - q)), norm_err=float(abs(pn.sum() - 1)))
        # momentum-resolved: lowest level and weight per even momentum; E5 and E7
        Tv = np.empty_like(v2)
        Tv[perm2, :] = v2                                   # T applied to every eigenvector
        ok5 = True; ok7 = True; rows = []; odd_weight = 0.0
        for j in range(n2):
            k = 2 * np.pi * j / n2
            # weight of each eigen-level in momentum sector k:  use the projector P_k on Omega and on H eigenspaces
            Pk_Om = sum(np.exp(-1j * k * r) * apply_T(Om, perm2, r) for r in range(n2)) / n2
            ak = v2.conj().T @ Pk_Om
            wkk = float(np.sum(np.abs(ak) ** 2))
            if j % 2 == 1:
                odd_weight = max(odd_weight, wkk); continue
            jj = j // 2
            # lowest 2L level in this momentum sector (matrix-free projected Lanczos)
            def mv(x, k=k):
                Px = sum(np.exp(-1j * k * r) * apply_T(x, perm2, r) for r in range(n2)) / n2
                return H2 @ Px - 2 * EL * Px + 1e3 * (x - Px)
            if d ** n2 <= 300:
                Hk = np.array([mv(np.eye(d ** n2, dtype=complex)[:, a]) for a in range(d ** n2)]).T
                emin = np.linalg.eigvalsh((Hk + Hk.conj().T) / 2)[0]
            else:
                emin = spla.eigsh(spla.LinearOperator((d ** n2, d ** n2), matvec=mv, dtype=complex), k=1, which='SA', v0=Pk_Om + 1e-3 * rng.normal(size=d ** n2), tol=1e-10)[0][0]
            m1k = float(np.sum(np.abs(ak) ** 2 * om))
            if wkk > 1e-12:
                ok5 &= bool(emin <= m1k / wkk + 1e-8)
                for t in (0.5, 2.0, 8.0):
                    Fk = np.sum(np.abs(ak) ** 2 * np.exp(-t * om))
                    ok7 &= bool(Fk >= wkk * np.exp(-t * m1k / wkk) - 1e-12)
            rows.append(dict(k_index=jj, w_k=wkk, m1k_L_over_q=m1k * L / q, omega_min=float(emin), mean_energy=(m1k / wkk if wkk > 1e-12 else None)))
        res.update(odd_momentum_weight=odd_weight, E5_ok=ok5, E7_ok=ok7, sectors=rows)
        # Cauchy-Schwarz |F(tau, r)| <= F(tau, 0)
        okcs = True
        for t in (0.5, 4.0):
            ev = v2 @ (np.exp(-t * om) * amp)
            F0 = np.vdot(Om, ev).real
            for r in range(1, L):
                okcs &= bool(abs(np.vdot(apply_T(Om, perm2, r), ev)) <= F0 + 1e-12)
        res["cauchy_schwarz_ok"] = okcs
    else:
        E2L = spla.eigsh(H2, k=1, which='SA', tol=1e-11)[0][0]
        D = E2L - 2 * EL
        res.update(E_2L=float(E2L), D=float(D), DL_over_M=float(D * L / M), S_L=S_L, coherent_bound_q_over_SL=q / S_L)
    return res

if __name__ == "__main__":
    cases = []
    for nm, h in (("XX", xxz(0.0)), ("XXZ Delta=0.5", xxz(0.5)), ("XXZ Delta=-0.5", xxz(-0.5)), ("Heisenberg", xxz(1.0))):
        for L in (4, 6):
            cases.append((nm, h, 2, L, True))
    cases.append(("XXZ Delta=0.5 + DM 0.3 (complex)", xxz_dm(0.5, 0.3), 2, 4, True))
    cases.append(("XXZ Delta=0.5 + DM 0.3 (complex)", xxz_dm(0.5, 0.3), 2, 6, True))
    cases.append(("random complex bond d=2", random_bond(2), 2, 5, True))
    cases.append(("random real bond d=2", random_bond(2, real=True), 2, 6, True))
    cases.append(("SU(3) swap", su_swap(3), 3, 3, True))
    cases.append(("random complex bond d=3", random_bond(3), 3, 3, True))
    hst = stack(xxz(0.5, 1.0), 2, xxz(0.0, 0.4), 2)
    cases.append(("stack XXZ(0.5,J=1) (x) XX(J=0.4), d=4", hst, 4, 3, True))
    cases.append(("stack XXZ(0.5,J=1) (x) XX(J=0.4), d=4", hst, 4, 4, False))
    allres = []
    for nm, h, d, L, full in cases:
        r = run(nm, h, d, L, full)
        allres.append(r)
        print("\n%s, d=%d, L=%d (ring momentum %.3f, ground degeneracy %d)" % (nm, d, L, r["kappa_momentum"], r["deg"]))
        print("  E1 |H_tw - H_2L| = %.1e ; E2 |q - 2(b-e)| = %.1e, q = %.6f, M = %.6f, q/4M = %.4f, ||rho2 - s(x)s||_1 = %.4f, Hoelder %s, Pinsker %s, V gauge err %.1e"
              % (r["E1_err"], r["E2_err"], r["q"], r["M"], r["q_over_4M"], r["tracenorm"], r["hoelder_ok"], r["pinsker_ok"], r["V_gauge_err"]))
        print("  E3 |<Om|T^r|Om> - Tr rho_r^2| = %.1e, min_k w_k = %.2e, T^L=swap err %.1e ; E4 |Re K - q delta| = %.1e, max |Im K| = %.1e, pair err %.1e ; E6 |m2 - <V^2>| = %.1e, <V^2>/16M^2 = %.4f"
              % (r["E3_err"], r["wk_min"], r["TL_is_swap_err"], r["E4_re_err"], r["E4_im_max"], r["E4_pair_err"], r["E6_m2_err"], r["m2_over_16M2"]))
        if full:
            print("  D = %.6f, L D/M = %.4f, p0 = %.6f <= S_L/L = %.6f: %s ; q/S_L = %.6f ; E5 %s, E6 chain %s, tail %s, E7 %s, Cauchy-Schwarz %s, odd-momentum weight %.1e"
                  % (r["D"], r["DL_over_M"], r["p0"], r["S_L"] / L, r["p0_le_w0"], r["coherent_bound_q_over_SL"], r["E5_ok"], r["E6_chain_ok"], r["E6_tail_ok"], r["E7_ok"], r["cauchy_schwarz_ok"], r["odd_momentum_weight"]))
            print("  per even momentum: L m1(k)/q =", np.round([s["m1k_L_over_q"] for s in r["sectors"]], 10).tolist())
        else:
            print("  D = %.6f, L D/M = %.4f, q/S_L = %.6f" % (r["D"], r["DL_over_M"], r["coherent_bound_q_over_SL"]))
    # factorization on the stack (L = 4): q, D, purities of the d=4 chain against the two factors
    a = run("XXZ(0.5)", xxz(0.5, 1.0), 2, 4, True); b = run("XX(0.4)", xxz(0.0, 0.4), 2, 4, True); s = allres[-1]
    print("\nstack factorization at L=4:  q: %.8f vs %.8f ;  D: %.8f vs %.8f ;  S_L-type product check via w_0: skipped (purities multiply pointwise)"
          % (s["q"], a["q"] + b["q"], s["D"], a["D"] + b["D"]))
    allres.append(dict(name="stack factorization L=4", q_stack=s["q"], q_sum=a["q"] + b["q"], D_stack=s["D"], D_sum=a["D"] + b["D"]))
    json.dump(allres, open("ed_identities.json", "w"), indent=1, default=float)
