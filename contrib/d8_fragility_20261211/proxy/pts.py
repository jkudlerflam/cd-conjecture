"""Band proxies specified by their Fermi points: eps(k) = s * prod_j sin((k - p_j)/2) / max|.|, a trigonometric
polynomial of degree F (range-F complex hopping) with zeros exactly at the 2F points p_j.  For reciprocal
p = {+-k_a} it equals the effective_d8 proxy prod_a (cos k - cos k_a) up to normalisation.
Variants (F=3, half filling; F=4 at filling 3/7):
  base  : real member momenta (reciprocal, k_a + k_{F+1-a} = pi)
  A<d>  : reciprocal (Cooper kept), pi-sums detuned by d            [kills umklapp/pi-pair resonances]
  B<d>  : k -> pi - k kept, reciprocity broken by d (Cooper sums +-d) [kills Cooper resonances]
  C<d>  : generic shifts ~d, all pair sums separated                  [kills all]
"""
import numpy as np
from itertools import combinations_with_replacement, combinations

KR = {3: [0.388825241685, np.pi/2, 2.752767414022]}
KR[2] = [np.pi*(1-7/15)/2, np.pi - np.pi*(1-7/15)/2]   # walk-1/8 n=2 momenta (0.8094, 2.3322) moved to filling 7/15
_a4 = 0.587479955077
KR[4] = [_a4, _a4 + 3*np.pi/14, np.pi - _a4 - 3*np.pi/14, np.pi - _a4]   # filling exactly 3/7


def recip(ks):
    return sorted([k for k in ks] + [-k for k in ks])


def _chir(F):
    """chirality (+1 R, -1 L) of the sorted base points: alternates, fixed by the sign convention of hoppings()."""
    p = recip(KR[F])
    return p, [(-1)**(i+1) for i in range(len(p))]


def _marg(p, ch):
    R = [k for k, c in zip(p, ch) if c > 0]
    L = [k for k, c in zip(p, ch) if c < 0]
    rl = [a+b for a in R for b in L]
    m_rl = min(chord(x-y) for x, y in combinations(rl, 2))
    m_rr = min(chord(x-y) for x in [a+b for a, b in combinations(R, 2)] for y in [a+b for a, b in combinations(L, 2)])
    return m_rl, m_rr


def _search(F, d, kind, seed=1, n=20000):
    """Shifts |s_j| <= d of the base points with sum(chirality*s) = 0 (filling fixed); maximise the margins
    that the variant must open, keeping the resonance it must keep."""
    p0, ch = _chir(F)
    p0 = np.array(p0); ch = np.array(ch)
    rng = np.random.default_rng(seed)
    best, bs = -1, None
    for _ in range(n):
        s = rng.uniform(-d, d, len(p0))
        if kind == "A":          # reciprocal: s(-p) = -s(p)
            s = (s - s[::-1])/2
        elif kind == "B":        # Q-symmetric: s(Q p) = -s(p), Q p = pi - p (mod 2 pi)
            q = [int(np.argmin([chord(np.pi - x - y) for y in p0])) for x in p0]
            s = (s - s[q])/2
        s = s - ch*np.dot(ch, s)/len(s)   # filling constraint
        if kind == "A":
            s = (s - s[::-1])/2
        if np.abs(s).max() > d:
            continue
        p = p0 + s
        if np.any(np.diff(p) < 0.15):
            continue
        m_rl, m_rr = _marg(p, ch)
        score = {"A": m_rr, "B": m_rl, "C": min(m_rl, m_rr)}[kind]
        if score > best:
            best, bs = score, s
    return sorted(p0 + bs)


def points(F, var):
    """Return sorted list of 2F Fermi points."""
    if var == "base":
        return recip(KR[F])
    return _search(F, float(var[1:]), var[0])


def hoppings(F, var, M=1024):
    p = np.array(points(F, var))
    ks = 2*np.pi*np.arange(M)/M
    e = np.prod(np.sin((ks[:, None] - p[None, :])/2), axis=1)
    e = e/np.abs(e).max()
    c = np.fft.fft(e)/M        # e(k) = sum_m c_m e^{i m k}... fft: c_m = (1/M) sum e(k_j) e^{-i m k_j}
    tt = np.zeros(F+1, complex)
    tt[0] = c[0].real
    for r in range(1, F+1):
        tt[r] = c[r]           # eps = t0 + sum_r (t_r e^{ikr} + c.c.)
    assert np.abs(c[F+1:M-F]).max() < 1e-12
    # occupied = eps < 0 must give arcs (L, R): fix overall sign by checking filling of arcs
    return tt


def eps(tt, k):
    k = np.asarray(k, float)
    return tt[0].real + sum(2*np.real(tt[r]*np.exp(1j*k*r)) for r in range(1, len(tt)))


def info(F, var):
    """var ending in 'n': band rescaled so that the mean Fermi velocity equals that of the base band."""
    if var.endswith("n"):
        tt, p, nu, v = info(F, var[:-1])
        _, _, _, v0 = info(F, "base")
        s = np.mean(np.abs(v0))/np.mean(np.abs(v))
        return tt*s, p, nu, [x*s for x in v]
    tt = hoppings(F, var)
    p = np.array(points(F, var))
    ks = np.linspace(-np.pi, np.pi, 1 << 16, endpoint=False)
    nu = float(np.mean(eps(tt, ks) < 0))
    v = [float(sum(np.real(1j*r*(tt[r]*np.exp(1j*k*r) - np.conj(tt[r])*np.exp(-1j*k*r))) for r in range(1, F+1))) for k in p]
    return tt, p, nu, v


def chord(x):
    return float(abs(2*np.sin(x/2)))


def margins(p, v):
    R = [k for k, w in zip(p, v) if w > 0]
    L = [k for k, w in zip(p, v) if w < 0]
    rl = [ka+kb for ka in R for kb in L]
    out = dict(RL_RL=min(chord(x-y) for x, y in combinations(rl, 2)))
    rr = [ka+kb for ka, kb in combinations_with_replacement(R, 2)]
    ll = [ka+kb for ka, kb in combinations_with_replacement(L, 2)]
    out["RR_LL"] = min(chord(x-y) for x in rr for y in ll)
    out["RR_LL_distinct"] = min(chord(x-y) for x in [a+b for a, b in combinations(R, 2)] for y in [a+b for a, b in combinations(L, 2)])
    return out


if __name__ == "__main__":
    for F, vs in ((3, ["base", "A0.15", "A0.3", "B0.15", "B0.3", "C0.15", "C0.3"]),
                  (4, ["base", "A0.15", "A0.3", "B0.15", "B0.3", "C0.15", "C0.3"])):
        for var in vs:
            tt, p, nu, v = info(F, var)
            print(F, var, "nu=%.5f" % nu, "p=", np.round(p, 3), "v=", np.round(v, 2),
                  {a: round(b, 3) for a, b in margins(p, v).items()}, "|t|=", np.round(np.abs(tt), 3))
