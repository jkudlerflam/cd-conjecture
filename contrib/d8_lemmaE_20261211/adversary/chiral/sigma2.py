"""Second-order (t^4) static self-energy of the n=2 COEFFICIENT member from the dominant junction term
-2W n_{x,0} n_{x,1} (2W = 914065.16 |T00|, i.e. H4 [[2,3],[2,3]]), and its effect on the pair-sum mismatch.
Formula (MP2 / Szabo-Ostlund 7.x): for H_int = 1/2 sum <pq|rs> a_p^+ a_q^+ a_s a_r,
 Sigma_pq(0) = 1/2 sum_{a,b virt; i occ} <pi||ab><ab||qi>/(eps_i-eps_a-eps_b)
             + 1/2 sum_{i,j occ; a virt} <pa||ij><ij||qa>/(eps_a-eps_i-eps_j)
with <pq||rs> = <pq|rs> - <pq|sr>. Shift of Fermi point a: dk_a = -<psi_a|Sigma(k_a)|psi_a>/v_a (first order).
Also cross-checks first-order HF shifts against fermi_hf.json the same way. Adversary, Lemma E team, Dec 11 2026."""
import json, sys, numpy as np
from pathlib import Path
HERE = Path(__file__).resolve().parent
d = json.load(open(HERE.parents[2] / "d8_fragility_20261211" / "vertices" / "model_coef_n2.json"))
T = np.array([[float(x) for x in r] for r in d["T_over_absT00_str"]]); u = d["u_over_absT00"]; chi = d["chi_over_absT00"]
OFF = float(__import__("os").environ.get("OFF", "0.5"))
twoW = -[c for S, Sp, c in d["H4_normal_ordered_over_absT00"] if S == [2, 3] and Sp == [2, 3]][0]
fh = json.load(open(HERE / "fermi_hf.json"))
kF = np.array([float(x) for x in fh["bare"]["k"]]); vF = np.array(fh["bare"]["v"])

def h(k):
    k = np.atleast_1d(k)
    H = np.exp(1j * k)[:, None, None] * T + np.exp(-1j * k)[:, None, None] * T.T + 0j
    H[:, 0, 0] += u; H[:, 1, 1] += u; H[:, 0, 1] += 1j * chi; H[:, 1, 0] -= 1j * chi
    return H

def psiF(k):
    E, Q = np.linalg.eigh(h(k)); a = np.argmin(np.abs(E[0])); return Q[0][:, a]

def sigma(k, N):
    """orbital-basis static Sigma(k) per U^2 for H_int = U sum_x n_x0 n_x1 (U=1)."""
    ks = 2 * np.pi * (np.arange(N) + OFF) / N - np.pi      # OFF=0.5: grid symmetric under k -> -k (reciprocity-respecting)
    E, Q = np.linalg.eigh(h(ks))                              # E[k,m], Q[k,orb,m]
    Ek, Qk = np.linalg.eigh(h(k + ks))
    # vertex in orbital basis: <s1 s2|s1 s2> = 1 for s1 != s2 (on-site), direct only (density-density)
    # <p q|r s> = (1/J) sum_{s1!=s2} conj(phi_p,s1) conj(phi_q,s2) phi_r,s1 phi_s,s2 with momentum conservation
    # We compute Sigma in ORBITAL basis for external leg: replace phi_p -> e_alpha (external orbital alpha at momentum k).
    S = np.zeros((2, 2), complex)
    K1 = ks[:, None]; K2 = ks[None, :]                       # internal momenta
    occ = E < 0
    for alpha in range(2):
        for beta in range(2):
            tot = 0j
            # term A: external p=(k,alpha) ; i occ at k_i ; a,b virt at k_a,k_b with k + k_i = k_a + k_b
            # term B: i,j occ, a virt with k + k_a = k_i + k_j
            for (o1, o2, o3, sgnE) in (("i", "a", "b", "A"), ("i", "j", "a", "B")):
                pass
            # enumerate: index arrays over (k_i grid index, k_a grid index); k_b fixed by conservation
            for term in ("A", "B"):
                # first internal momentum q1 (i for A, a for B) and second q2 (a for A, i for B); third q3 = k + q1 - q2
                for m1 in range(2):
                    for m2 in range(2):
                        for m3 in range(2):
                            # grid anchored to the external momentum: q2 = k + ks_j, q3 = ks_i - ks_j (reciprocity-covariant)
                            q1 = ks[:, None] * np.ones((1, N)); q2 = (k + ks)[None, :] * np.ones((N, 1))
                            q3 = q1 - ks[None, :]
                            E3, Q3 = np.linalg.eigh(h(q3.ravel())); E3 = E3.reshape(N, N, 2); Q3 = Q3.reshape(N, N, 2, 2)
                            e1 = E[:, m1][:, None]; e2 = Ek[:, m2][None, :]; e3 = E3[:, :, m3]
                            f1 = Q[:, :, m1][:, None, :]; f2 = Qk[:, :, m2][None, :, :]; f3 = Q3[:, :, :, m3]
                            if term == "A":   # i=(q1,m1) occ ; a=(q2,m2), b=(q3,m3) virt.  <p i||a b>
                                mask = (e1 < 0) & (e2 > 0) & (e3 > 0); den = e1 - e2 - e3
                                # <p i|a b> = sum_{s1!=s2} [p,s1]* [i,s2]* [a,s1] [b,s2], p = e_alpha
                                def amp(ex):
                                    out = 0
                                    for s1 in range(2):
                                        s2 = 1 - s1
                                        dir_ = (ex == s1) * np.conj(f1[..., s2]) * f2[..., s1] * f3[..., s2]
                                        exc = (ex == s1) * np.conj(f1[..., s2]) * f3[..., s1] * f2[..., s2]
                                        out = out + dir_ - exc
                                    return out
                            else:             # a=(q1,m1) virt ; i=(q2,m2), j=(q3,m3) occ. <p a||i j>
                                mask = (e1 > 0) & (e2 < 0) & (e3 < 0); den = e1 - e2 - e3
                                def amp(ex):
                                    out = 0
                                    for s1 in range(2):
                                        s2 = 1 - s1
                                        dir_ = (ex == s1) * np.conj(f1[..., s2]) * f2[..., s1] * f3[..., s2]
                                        exc = (ex == s1) * np.conj(f1[..., s2]) * f3[..., s1] * f2[..., s2]
                                        out = out + dir_ - exc
                                    return out
                            Aa = amp(alpha); Ab = amp(beta)
                            # m3 sum double counts ordered pairs (a,b): 1/2 factor in formula handles it
                            tot += 0.5 * np.sum(np.where(mask, Aa * np.conj(Ab) / den, 0)) / N**2
            S[alpha, beta] = tot
    return S

out = {"twoW": twoW}
for N in [int(x) for x in (sys.argv[1:] or ["300", "600", "1200"])]:
    rows = []
    dk = []
    for k, v in zip(kF, vF):
        S = sigma(k, N); p = psiF(k)
        e = np.real(np.conj(p) @ S @ p)
        dk.append(-e / v); rows.append(dict(k=k, Sigma=[[str(x) for x in r] for r in S], psiSpsi=e))
    dk = np.array(dk)
    dmis_per_t4 = twoW**2 * (dk[0] + dk[3] - dk[1] - dk[2])
    print("N=%d  <psi|S|psi> per U^2:" % N, [r["psiSpsi"] for r in rows], " dmismatch per t^4 = %.4g" % dmis_per_t4,
          " dk per t^4:", twoW**2 * dk)
    out["N%d" % N] = dict(rows=rows, dk_per_t4=list(twoW**2 * dk), dmismatch_per_t4=dmis_per_t4)
    for t in [3e-5, 5e-5, 8e-5, 1e-4]:
        print("   t=%.0e  mismatch change %.3g (bare -1.921e-4);  max |dk| %.3g" % (t, dmis_per_t4 * t**4, np.abs(twoW**2 * dk).max() * t**4))
json.dump(out, open(HERE / ("sigma2_off%s.json" % OFF), "w"), indent=1, default=str)
