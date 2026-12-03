# Independent recount of leading-order Fermi points of the head-wall chain from the stored exact blocks.
import json, sys, mpmath as mp
from fractions import Fraction as F
mp.mp.dps = 60
D = sys.argv[1]
def frac(s): return mp.mpf(F(s).numerator) / F(s).denominator
def clock_r(n):  # walker ground state on n+1 positions: v_p^2 = 2 sin^2(pi(p+1)/(n+2))/(n+2)
    v2 = [2*mp.sin(mp.pi*(p+1)/(n+2))**2/(n+2) for p in range(n+1)]
    return v2, [mp.fsum(v2[:i+1]) for i in range(n)]
for name in ("n3_minimal", "n4_hR", "n4_minimal"):
    w = json.load(open(f"{D}/witnesses/{name}.json")); n = w["n"]
    b = json.load(open(f"{D}/certificates/blocks_leading_n{n}.json"))
    M = mp.matrix([[frac(x) for x in row] for row in b["M_centre"]])
    T = mp.matrix([[frac(x) for x in row] for row in b["T_centre"]])
    u = abs(T[n-1, 0]); umax = max(abs(T[i, j]) for i in range(n) for j in range(n))
    M /= u; T /= u
    v2, r = clock_r(n); c = {k: frac(x) for k, x in w["controls"].items()}
    C = mp.matrix(n, n)
    for i in range(n):
        C[i, i] += c.get("mu", 0) + c.get("hR", 0)*r[i]
    for i in range(n-1):
        z = mp.mpc(c.get("kRre", 0), c.get("kRim", 0)) * r[i]
        C[i, i+1] += z; C[i+1, i] += mp.conj(z)
    H0 = M + C
    def f(k):
        e = mp.exp(1j*k); H = H0 + e*T + mp.conj(e)*T.T
        return mp.re(mp.det(H))
    N = 6000
    ks = [-mp.pi + 2*mp.pi*j/N for j in range(N+1)]
    vals = [f(k) for k in ks]
    roots = []
    for j in range(N):
        if vals[j] == 0 or vals[j]*vals[j+1] < 0:
            a, bb = ks[j], ks[j+1]
            for _ in range(80):
                m = (a+bb)/2
                if f(a)*f(m) <= 0: bb = m
                else: a = m
            roots.append((a+bb)/2)
    sums = sorted(mp.fmod(roots[i]+roots[j] + 4*mp.pi, 2*mp.pi) for i in range(len(roots)) for j in range(i, len(roots)))
    gaps = [sums[i+1]-sums[i] for i in range(len(sums)-1)] + [sums[0] + 2*mp.pi - sums[-1]]
    chord = 2*mp.sin(min(gaps)/2)
    print(f"{name}: n={n}  u/max|T|={mp.nstr(u/umax,6)}  last column of T zero: {all(T[i,n-1]==0 for i in range(n))}  "
          f"sign changes on {N} points: {len(roots)} (degree bound {2*(n-1)})  min pair-sum chord {mp.nstr(chord,4)}  "
          f"min |f| on grid {mp.nstr(min(abs(x) for x in vals),3)}")
