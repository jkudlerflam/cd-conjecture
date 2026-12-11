"""Band proxies: eps(k) = prod_a (cos k - cos k_a) / max|.| (+ optional reciprocity-breaking -eta sin(r k)).
Free analysis at fixed filling: chemical potential, Fermi points, velocities, resonance margins."""
import numpy as np
from itertools import combinations_with_replacement, combinations

K = {2: [0.809417375509, 2.33217528746],
     3: [0.388825241685, 1.570796327806, 2.752767414022],
     4: [0.587479955077, 1.257302378964, 1.88429027465, 2.554112698538]}
# F=4 with filling tuned to exactly 3/7 (k_2 -> pi - k_3 pair moved by +0.0034, preserving k_a + k_{5-a} = pi)
def k4_37():
    a = K[4][0]; b = a + 3*np.pi/14
    return [a, b, np.pi - b, np.pi - a]
K["4r"] = k4_37()
# F=2 at filling 7/15 (k1 moved 0.809 -> 0.838)
K["2r"] = [np.pi*(1-7/15)/2, np.pi - np.pi*(1-7/15)/2]


def hoppings(kfs, eta=0.0, r_eta=1):
    """r_eta: int r (adds -eta sin(r k)) or 'mix' (adds -eta [sin k + 0.7 sin 2k])."""
    if r_eta == "mix":
        tt = hoppings(kfs, eta, 1)
        tt[2] += 1j*0.7*eta/2
        return tt
    """t[r], r=0..R, complex: H = sum_x t0 n_x + sum_{r>0} (t_r c^dag_x c_{x+r} + h.c.);
    eps(k) = t0 + sum_r (t_r e^{ikr} + c.c.)."""
    p = np.poly1d([1.0])
    for ka in kfs:
        p = p*np.poly1d([1.0, -np.cos(ka)])
    M = 4096
    ks = 2*np.pi*np.arange(M)/M
    e = p(np.cos(ks))
    e = e/np.abs(e).max()
    t = np.fft.fft(e)/M  # t_r coefficient of e^{-ikr}... symmetric so real
    R = max(len(kfs), r_eta)
    tt = np.zeros(R+1, complex)
    tt[0] = t[0].real
    for r in range(1, len(kfs)+1):
        tt[r] = t[r].real
    if eta:
        tt[r_eta] += 1j*eta/2   # gives -eta sin(r k)
    return tt


def eps(tt, k):
    k = np.asarray(k, float)
    out = np.full(k.shape, tt[0].real)
    for r in range(1, len(tt)):
        out = out + 2*np.real(tt[r]*np.exp(1j*k*r))
    return out


def free(tt, nu, M=1 << 16):
    """Fermi points at filling nu on the infinite chain: mu, list of (k, velocity)."""
    ks = 2*np.pi*np.arange(M)/M - np.pi
    e = eps(tt, ks)
    es = np.sort(e)
    n = int(round(nu*M))
    mu = 0.5*(es[n-1]+es[n])
    s = np.sign(e-mu)
    idx = np.where(s != np.roll(s, -1))[0]
    pts = []
    from scipy.optimize import brentq
    for i in idx:
        a, b = ks[i], ks[i]+2*np.pi/M
        if (eps(tt, a)-mu)*(eps(tt, b)-mu) > 0:
            continue
        k = brentq(lambda q: eps(tt, q)-mu, a, b)
        v = float(np.real(sum(2j*r*tt[r]*np.exp(1j*k*r) for r in range(1, len(tt)))).real)
        v = float(sum(np.real(1j*r*(tt[r]*np.exp(1j*k*r) - np.conj(tt[r])*np.exp(-1j*k*r))) for r in range(1, len(tt))))
        pts.append((float(k), v))
    return float(mu), pts


def chord(x):
    return abs(2*np.sin(x/2))


def margins(pts):
    """Resonance margins (chord of momentum mismatch, mod 2pi) of nontrivial 2->2 processes among Fermi points.
    cooper: (R_a, L_b) -> (R_c, L_d) with {a,b} != {c,d} and not forward (a=c,b=d) -- generic for any band
            would be exchange (a,b)->(b,a) [ignored if a!=b?]. We report:
      'RL_nontrivial': min over pair sums k_R + k_L with distinct unordered pairs (includes Cooper (k,-k)).
      'RR_LL'        : min over |(k_R1 + k_R2) - (k_L1 + k_L2)| (chirality-changing pair processes, e.g. umklapp).
      'all'          : min over all distinct unordered pair sums (pairsums.py convention)."""
    R = [k for k, v in pts if v > 0]
    L = [k for k, v in pts if v < 0]
    out = {}
    rl = [(a, b, ka+kb) for a, ka in enumerate(R) for b, kb in enumerate(L)]
    out["RL_RL"] = min([chord(x[2]-y[2]) for x, y in combinations(rl, 2)], default=None)
    rr = [ka+kb for ka, kb in combinations_with_replacement(R, 2)]
    ll = [ka+kb for ka, kb in combinations_with_replacement(L, 2)]
    out["RR_LL"] = min(chord(x-y) for x in rr for y in ll)
    allk = [k for k, v in pts]
    s = [ka+kb for ka, kb in combinations_with_replacement(allk, 2)]
    out["all"] = min(chord(x-y) for x, y in combinations(s, 2))
    return out


if __name__ == "__main__":
    for F in (2, 3, 4, "4r", "2r"):
        for eta, r in ((0, 1), (0.1, 1), (0.1, 2), (0.1, "mix"), (0.2, "mix"), (0.3, "mix")):
            tt = hoppings(K[F], eta, r)
            nu = {2: 0.4848, 3: 0.5, 4: 0.4264, "4r": 3/7, "2r": 7/15}[F]
            if F in (2, 4):
                # exact filling of the true member
                ks = np.linspace(-np.pi, np.pi, 1 << 16, endpoint=False)
                nu = float(np.mean(eps(hoppings(K[F]), ks) < 0))
            mu, pts = free(tt, nu)
            m = margins(pts)
            print(F, eta, r, "nu=%.4f mu=%.4f" % (nu, mu), "k=", np.round([p[0] for p in pts], 4),
                  "v=", np.round([p[1] for p in pts], 3), {a: (None if b is None else round(b, 4)) for a, b in m.items()})
