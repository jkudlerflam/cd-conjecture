"""Independent recomputation (adversary, Lemma E team, Dec 11 2026) for the n=2 COEFFICIENT member.
Inputs: only d8_fragility_20261211/vertices/model_coef_n2.json (T, u, chi, H4 normal-ordered monomials).
(1) Fermi points / velocities / pair-sum mismatch from det h(k) = 0 at 50 digits (own bisection, no polyroots).
(2) First-order Hartree-Fock one-body correction t^2*Dh(k) from ALL H4 monomials (1-body + mean field of 2-body),
    with free ground-state correlations; Fermi points of h0 + t^2 Dh for fixed u (grand canonical, physical control)
    and for fixed density (mu retuned); mismatch delta(t).
Writes fermi_hf.json."""
import json, sys, numpy as np, mpmath as mp
from pathlib import Path
HERE = Path(__file__).resolve().parent
M = HERE.parents[2] / "d8_fragility_20261211" / "vertices" / "model_coef_n2.json"
d = json.load(open(M)); n = int(d["n"])
mp.mp.dps = 50
Tm = mp.matrix([[mp.mpf(x) for x in r] for r in d["T_over_absT00_str"]])
u = mp.mpf(str(d["u_over_absT00"])); chi = mp.mpf(str(d["chi_over_absT00"]))
T = np.array([[float(x) for x in r] for r in d["T_over_absT00_str"]])

def h_mp(k, dh=None, mu=0):
    H = mp.expj(k) * Tm + mp.expj(-k) * Tm.T
    for i in range(n):
        H[i, i] += u - mu
        if i + 1 < n:
            H[i, i + 1] += 1j * chi; H[i + 1, i] -= 1j * chi
    if dh is not None:
        H += dh(k)
    return H

def h_np(k, Dh=None, s=0.0, mu=0.0):
    k = np.atleast_1d(k)
    H = np.exp(1j * k)[:, None, None] * T + np.exp(-1j * k)[:, None, None] * T.T + 0j
    for i in range(n):
        H[:, i, i] += float(u) - mu
        if i + 1 < n:
            H[:, i, i + 1] += 1j * float(chi); H[:, i + 1, i] -= 1j * float(chi)
    if Dh is not None:
        H += s * Dh(k)
    return H

def fermi_points(Hfun, N=400000, prec=True):
    ks = 2 * np.pi * (np.arange(N) + 0.5) / N - np.pi
    dets = np.real(np.linalg.det(Hfun(ks)))
    idx = np.nonzero(np.sign(dets[:-1]) != np.sign(dets[1:]))[0]
    out = []
    for i in idx:
        a, b = ks[i], ks[i + 1]
        if prec:
            f = lambda k: mp.re(mp.det(Hfun_mp(k)))
            r = mp.findroot(f, (mp.mpf(a), mp.mpf(b)), solver="anderson")
        else:
            for _ in range(80):
                m = 0.5 * (a + b)
                if np.sign(np.real(np.linalg.det(Hfun(m))[0])) == np.sign(dets[i]): a = m
                else: b = m
            r = 0.5 * (a + b)
        out.append(r)
    return out

# ---------- (1) bare Fermi data at 50 digits
Hfun_mp = lambda k: h_mp(k)
kF = fermi_points(lambda k: h_np(k))
res = {"bare": {}}
vs = []
for k in kF:
    H = h_mp(k); E, Q = mp.eighe(H)
    a = min(range(n), key=lambda i: abs(E[i])); psi = Q[:, a]
    dH = 1j * mp.expj(k) * Tm - 1j * mp.expj(-k) * Tm.T
    vs.append(float(mp.re((psi.H * dH * psi)[0])))
mis = mp.re((kF[0] + kF[3]) - (kF[1] + kF[2]))
res["bare"] = dict(k=[mp.nstr(k, 30) for k in kF], v=vs, pair_mismatch_03_12=mp.nstr(mis, 20),
                   chord=mp.nstr(abs(2 * mp.sin(mis / 2)), 20),
                   k_asym=[mp.nstr(kF[0] + kF[3], 15), mp.nstr(kF[1] + kF[2], 15)])
print("bare k:", [mp.nstr(k, 15) for k in kF]); print("v:", vs); print("mismatch (k0+k3)-(k1+k2):", mp.nstr(mis, 15))

# ---------- (2) Hartree-Fock first-order one-body
# free ground-state correlations G_ij(r) = <c^dag_{x,i} c_{x+r,j}>, r = -1,0,1
Nk = 2000000
ks = 2 * np.pi * (np.arange(Nk) + 0.5) / Nk - np.pi
def corr(Hk, ks):
    G = {r: np.zeros((n, n), complex) for r in (-1, 0, 1)}
    E, Q = np.linalg.eigh(Hk)
    for m in range(n):
        occ = E[:, m] < 0
        q = Q[occ, :, m]; kk = ks[occ]
        for r in G:
            # c_{x,i} = J^-1/2 sum_k e^{ikx} sum_m Q_im(k) a_m(k);  <c^dag_{x,i} c_{x+r,j}> = 1/J sum_k e^{ikr} conj(Q_i) Q_j
            G[r] += np.einsum("k,ki,kj->ij", np.exp(1j * kk * r), np.conj(q), q) / len(ks)
    return G
G = corr(h_np(ks), ks)
print("<n0>,<n1> =", G[0][0, 0].real, G[0][1, 1].real, " <c0^dag c1>_onsite =", G[0][0, 1])
# mode index p -> (cell offset, orbital)
def mode(p): return (0, p) if p < n else (1, p - n)
# Build Dh as dictionary of hoppings: Dh_hop[(r)][i,j] coefficient of c^dag_{x,i} c_{x+r,j} summed over x
hop = {r: np.zeros((n, n), complex) for r in (-1, 0, 1)}
def add(pa, pb, c):  # c * c^dag_pa c_pb
    (xa, ia), (xb, ib) = mode(pa), mode(pb); hop[xb - xa][ia, ib] += c
def g(pa, pb):  # <c^dag_pa c_pb>
    (xa, ia), (xb, ib) = mode(pa), mode(pb); return G[xb - xa][ia, ib]
for S, Sp, c in d["H4_normal_ordered_over_absT00"]:
    if len(S) == 1:
        add(S[0], Sp[0], c)
    elif len(S) == 2:
        # c c^dag_a c^dag_b c_{b'} c_{a'}  (Sp=[a',b'] -> c_{Sp1} c_{Sp0})
        a, b = S; ap, bp = Sp
        # Wick (HF): c^dag_a c^dag_b c_bp c_ap -> <a ap> b^dag bp + <b bp> a^dag ap - <a bp> b^dag ap - <b ap> a^dag bp
        add(b, bp, c * g(a, ap)); add(a, ap, c * g(b, bp)); add(b, ap, -c * g(a, bp)); add(a, bp, -c * g(b, ap))
def Dh(k):
    k = np.atleast_1d(k)
    return (hop[0][None] + np.exp(1j * k)[:, None, None] * hop[1][None] + np.exp(-1j * k)[:, None, None] * hop[-1][None])
# hermiticity check
Dk = Dh(np.array([0.3])); print("Dh hermitian err:", np.abs(Dk - np.conj(np.transpose(Dk, (0, 2, 1)))).max())
Dh0 = hop[0] + hop[0].conj().T; Dh0 = 0.5 * Dh0  # report symmetrized onsite
print("onsite Dh per t^2:\n", np.round(hop[0], 4)); print("r=+1 Dh per t^2:\n", np.round(hop[1], 6))
res["HF"] = dict(n0=G[0][0, 0].real, n1=G[0][1, 1].real, c0c1_onsite=[G[0][0, 1].real, G[0][0, 1].imag],
                 onsite_per_t2=[[str(x) for x in r] for r in hop[0]], hop_p1_per_t2=[[str(x) for x in r] for r in hop[1]])
dens0 = (G[0][0, 0] + G[0][1, 1]).real

def kF_float(Hf):
    N = 400000; kk = 2 * np.pi * (np.arange(N) + 0.5) / N - np.pi
    dets = np.real(np.linalg.det(Hf(kk))); idx = np.nonzero(np.sign(dets[:-1]) != np.sign(dets[1:]))[0]
    out = []
    for i in idx:
        a, b = kk[i], kk[i + 1]; sa = np.sign(dets[i])
        for _ in range(60):
            m = 0.5 * (a + b)
            if np.sign(np.real(np.linalg.det(Hf(m)))[0]) == sa: a = m
            else: b = m
        out.append(0.5 * (a + b))
    return out

def density(Hf):
    kk = 2 * np.pi * (np.arange(200000) + 0.5) / 200000 - np.pi
    E = np.linalg.eigvalsh(Hf(kk)); return (E < 0).sum() / len(kk)

rows = []
for t in [1e-6, 3e-6, 1e-5, 2e-5, 3e-5, 5e-5, 8e-5, 1e-4, 2e-4, 5e-4, 1.12e-3]:
    s = t * t
    for mode_ in ("fixed_u", "fixed_density"):
        mu = 0.0
        if mode_ == "fixed_density":
            lo, hi = -5.0, 5.0
            for _ in range(60):
                m = 0.5 * (lo + hi)
                if density(lambda k: h_np(k, Dh, s, m)) > dens0: hi = m
                else: lo = m
            mu = 0.5 * (lo + hi)
        ks_ = kF_float(lambda k: h_np(k, Dh, s, mu))
        row = dict(t=t, mode=mode_, mu=mu, nF=len(ks_), k=list(ks_))
        if len(ks_) == 4:
            row["mismatch"] = (ks_[0] + ks_[3]) - (ks_[1] + ks_[2])
        rows.append(row)
        print(t, mode_, "mu=%.4g" % mu, "nF=", len(ks_), "k=", np.round(ks_, 6), "mismatch=", row.get("mismatch"))
res["scan"] = rows
json.dump(res, open(HERE / "fermi_hf.json", "w"), indent=1, default=str)
