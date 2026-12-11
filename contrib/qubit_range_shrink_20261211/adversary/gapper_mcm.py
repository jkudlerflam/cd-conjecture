"""Adversary: how large must Lam/Delta be? Exact asymptotic threshold for the classical bond
h = |e_ab><e_ab| (one excited pair; h' = -Delta on every other label pair, so every firing gate can sit at -Delta
by choosing labels that avoid that pair -- valid whenever d >= 2 and the words in a gate can be chosen freely, which we
do NOT assume: we compute the threshold for the relaxed classical model E(sigma) = -Delta*g(sigma) + Lam*P(sigma),
g = #firing gate windows, P = #bad r_p-windows, which is exact for h' = -Delta*1 on G (a lower envelope of all
bonds with bandwidth Delta). Legal ring strings have g = L/l.
kappa_crit = sup over periodic illegal strings of (g - L/l)/P   (max cycle ratio on the de Bruijn graph).
For Lam/Delta < kappa_crit, long rings of the relaxed model have illegal states below the legal ground energy.
usage: python3 gapper_mcm.py NAME RP
"""
import sys, json
from fractions import Fraction
import numpy as np
from gapper_finite import setup, factors


def main(name, rp):
    W, nd, l, rd, G = setup(name)
    F = set(factors(W, l, rp))
    r = max(rd, rp)
    nn = 2 ** (r - 1)
    # edges: r-bit string s, from s[:-1] to s[1:]
    g = np.zeros(2 ** r); p = np.zeros(2 ** r)
    for x in range(2 ** r):
        s = format(x, '0%db' % r)
        g[x] = s[-rd:] in G
        p[x] = s[-rp:] not in F

    def maxmean(kap):
        w = g - kap * p - 1.0 / l
        # Karp: D[k][v] max weight of walk of length k ending at v (from any start)
        D = np.zeros((nn + 1, nn))
        frm = np.arange(2 ** r) >> 1  # source node: first r-1 bits
        to = np.arange(2 ** r) & (nn - 1)
        for k in range(1, nn + 1):
            cand = D[k - 1][frm] + w
            Dk = np.full(nn, -np.inf)
            np.maximum.at(Dk, to, cand)
            D[k] = Dk
        ks = np.arange(nn)[:, None]
        with np.errstate(invalid='ignore'):
            M = (D[nn][None, :] - D[:nn]) / (nn - ks)
        M = np.where(np.isnan(M), np.inf, M)
        col = M.min(axis=0)
        col = col[np.isfinite(D[nn])]
        best = col.max()
        return best

    lo, hi = 0.0, 10.0
    for _ in range(40):
        mid = (lo + hi) / 2
        if maxmean(mid) > 1e-12:
            lo = mid
        else:
            hi = mid
    out = dict(name=name, rp=rp, kappa_crit=hi, rational_guess=str(Fraction(hi).limit_denominator(60)))
    # witness: shortest illegal cycle attaining near-crit ratio, brute force over cycle lengths <= 3*l+? by DP
    print(json.dumps(out)); sys.stdout.flush()


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]))
