"""Projector-smoothness length xi = max_k ||dP/dk||_F / sqrt(2) away from Fermi points (cells).

dP/dk from first-order perturbation: sum over occupied a, empty b of |<a|h'|b>|^2/(E_a-E_b)^2.
Coarse grid of K points then local golden-section refinement of the 8 highest peaks.
A sharp feature of width dk in P(k) gives correlations decaying over ~1/dk cells: interval entropies
then carry extra (massive-Dirac) contributions until l >> xi.
"""
import json, sys
import numpy as np
import mpmath as mp
from members import wall, coefficient_n2, chiral, dyadic_n11
from bands import mp_member, h_of_k


def lam(T, M, k):
    E, Q = mp.eighe(h_of_k(T, M, k))
    dH = 1j*mp.expj(k)*T - 1j*mp.expj(-k)*T.T
    n = len(E)
    X = Q.H*dH*Q
    s = mp.mpf(0)
    gapmin = mp.inf
    for a in range(n):
        for b in range(n):
            if E[a] < 0 < E[b]:
                s += abs(X[a, b])**2/(E[a]-E[b])**2
                gapmin = min(gapmin, E[b]-E[a])
    return float(mp.sqrt(s)), E


def run(m, dps, K):
    mp.mp.dps = dps
    T, M = mp_member(m)
    ks = np.linspace(-np.pi, np.pi, K, endpoint=False) + np.pi/K/3
    vals = [lam(T, M, k)[0] for k in ks]
    order = np.argsort(vals)[::-1]
    peaks = []
    used = []
    for i in order:
        if any(abs(i-j) < 3 for j in used):
            continue
        used.append(i)
        a, b = ks[i]-2*np.pi/K, ks[i]+2*np.pi/K
        f = lambda k: -lam(T, M, k)[0]
        g = (np.sqrt(5)-1)/2
        c, d = b-g*(b-a), a+g*(b-a)
        fc, fd = f(c), f(d)
        for _ in range(40):
            if fc < fd:
                b, d, fd = d, c, fc; c = b-g*(b-a); fc = f(c)
            else:
                a, c, fc = c, d, fd; d = a+g*(b-a); fd = f(d)
        peaks.append((float((a+b)/2), -min(fc, fd)/np.sqrt(2)))
        if len(peaks) == 8:
            break
    peaks.sort(key=lambda p: -p[1])
    return dict(member=m["name"], n=m["n"], dps=dps, K=K, xi_max=peaks[0][1], peaks=peaks)


if __name__ == "__main__":
    out = []
    specs = {"wall": [(wall(n), 30 + 7*n) for n in (2, 3, 4, 5, 6, 10)],
             "coef": [(coefficient_n2(), 30)], "chiral": [(chiral(), 80)], "dyadic": [(dyadic_n11(), 60)]}
    for w in sys.argv[1:]:
        for m, dps in specs[w]:
            r = run(m, dps, 1500 if m["n"] < 10 else 800)
            print(json.dumps(r), flush=True)
            out.append(r)
    json.dump(out, open(f"data/xi_{'_'.join(sys.argv[1:])}.json", "w"), indent=1)
