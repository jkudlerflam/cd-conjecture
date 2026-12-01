import mpmath as mp, sys, itertools
sys.path.insert(0, '.')
from fractions import Fraction as F
from exact_band import transfer
mp.mp.dps = 120
def profile_r(n):
    v2 = [mp.mpf(2)/(n+2)*mp.sin(mp.pi*(p+1)/(n+2))**2 for p in range(n+1)]
    return [mp.fsum(v2[:i+1]) for i in range(n-1)]      # r_i, i=0..n-2
def roots(n, Delta, D, mu_rel, kap_rel, verbose=True):
    m = n-1
    Tq = transfer(n, Delta, D)
    t00 = abs(Tq[0][0])
    T = mp.matrix(m, m)
    for i in range(m):
        for j in range(m): T[i, j] = mp.mpf(Tq[i][j].numerator)/Tq[i][j].denominator/(mp.mpf(t00.numerator)/t00.denominator)
    S = -(T + T.T)/2
    gam = sorted(mp.eigsy(S, eigvals_only=True))
    gmin = gam[0]
    mu = mu_rel*gmin; kap = kap_rel*gmin
    r = profile_r(n)
    M = mp.matrix(n, n)
    for i in range(n): M[i, i] = mu
    for i in range(n-1):
        M[i, i+1] = kap*r[i]; M[i+1, i] = mp.conj(kap)*r[i]
    Meff = M[:m, :m].copy()
    Meff[m-1, m-1] -= abs(M[m-1, m])**2/M[m, m]
    Ti = T**-1
    C = mp.matrix(2*m, 2*m)
    A1 = -Ti*T.T; A2 = -Ti*Meff
    for i in range(m):
        C[i, m+i] = 1
        for j in range(m):
            C[m+i, j] = A1[i, j]; C[m+i, m+j] = A2[i, j]
    ev = mp.eig(C, left=False, right=False)
    ks = []; off = 0
    for z in ev:
        if abs(abs(z)-1) < mp.mpf(10)**(-60): ks.append(mp.arg(z))
        else: off += 1
    ks.sort()
    if verbose:
        print(f"n={n} m={m} gam min/max = {mp.nstr(gmin,4)}/{mp.nstr(gam[-1],4)}  unit-circle roots {len(ks)} (off-circle {off})")
    # pair sums
    sums = []
    for a in range(len(ks)):
        for b in range(a, len(ks)):
            sums.append(mp.fmod(ks[a]+ks[b]+4*mp.pi, 2*mp.pi))
    sums.sort()
    gaps = [sums[i+1]-sums[i] for i in range(len(sums)-1)] + [sums[0]+2*mp.pi-sums[-1]]
    mind = min(gaps)
    rootgap = min([ks[i+1]-ks[i] for i in range(len(ks)-1)]) if len(ks) > 1 else None
    if verbose:
        print("   roots:", [mp.nstr(k, 12) for k in ks])
        print("   min root gap", mp.nstr(rootgap, 4), " min pair-sum gap", mp.nstr(mind, 4))
    return ks, mind, gam
if __name__ == "__main__":
    Delta = F(21, 10); D = F(20)
    for n in (3, 4, 5, 6):
        roots(n, Delta, D, mp.mpf('0.8'), mp.mpc('0.2', '0.25'))
