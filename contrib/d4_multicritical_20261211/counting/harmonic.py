"""Harmonic-dominance lemmas (README claims H1-H3).

(i)  The naive condition m|a_m| > sum_{j!=m} j|a_j| does NOT give exactly 2m zeros of eps'.
     Counterexample eps = cos k + 0.009 cos 100k (sum j|a_j| = 0.9 < 1).
(ii) Lemma H1 (arc lemma): f = A sin(mk+phi) + r with sup|r| <= alpha|A|, sup|r'| < sqrt(1-alpha^2) m|A|
     => exactly 2m zeros, all simple. Random test.
(iii) Lemma H2 (valuation): a_j(eps) analytic, |a_j| <= C (K eps)^j, nu = min_{j>=1} ord a_j.
     For small eps, #zeros(eps - mu) <= #zeros(eps') <= 2 deg g <= 2 nu, g = leading eps^nu part.
     Random families with the lower harmonics tuned away to order m-1 (so nu = m): count -> 2m;
     untuned (nu = 1): count -> 2.
(iv) Sturm-Hurwitz: harmonics < m absent => eps - a_0 has >= 2m zeros. Random test.
Runtime: ~10 s.
"""
import numpy as np
rng = np.random.default_rng(3)
K = np.linspace(0, 2 * np.pi, 2 ** 16, endpoint=False)


def zeros(f):
    s = np.sign(f)
    s[s == 0] = 1
    return int((s != np.roll(s, -1)).sum())


def trig(amp, ph, k=K, deriv=0):
    out = np.zeros_like(k)
    for j, (a, p) in enumerate(zip(amp, ph)):
        if deriv == 0:
            out += a * np.cos(j * k + p)
        elif deriv == 1:
            out += -j * a * np.sin(j * k + p)
    return out


# (i)
amp = np.zeros(101); amp[1] = 1; amp[100] = 0.009; ph = np.zeros(101)
e = trig(amp, ph); ep = trig(amp, ph, deriv=1)
print("(i) eps = cos k + 0.009 cos 100k:  #zeros eps' =", zeros(ep),
      "; max_mu #zeros(eps-mu) =", max(zeros(e - mu) for mu in np.linspace(-1.01, 1.01, 2001)))

# (ii)
bad = 0
for t in range(300):
    m = rng.integers(1, 7); A = rng.uniform(0.5, 2) * rng.choice([-1, 1]); phi = rng.uniform(0, 2 * np.pi)
    alpha = rng.uniform(0.05, 0.95); beta = np.sqrt(1 - alpha ** 2) * rng.uniform(0.0, 0.99)
    M = 40; c = rng.normal(size=M) * rng.uniform(0, 1, size=M) ** 3
    ps = rng.uniform(0, 2 * np.pi, M)
    r = trig(c, ps); rp = trig(c, ps, deriv=1)
    # rescale r so both bounds hold
    s = min(alpha * abs(A) / np.abs(r).max(), beta * m * abs(A) / max(np.abs(rp).max(), 1e-12))
    f = A * np.sin(m * K + phi) + s * r
    bad += zeros(f) != 2 * m
print("(ii) arc lemma, 300 random cases, failures:", bad)

# (iii)
def family_count(m, tuned, eps, Jmax=12, seed=0):
    rg = np.random.default_rng(seed)
    amps = np.zeros(Jmax + 1, complex)
    for j in range(1, Jmax + 1):
        for l in range(j, Jmax + 4):
            if tuned and j < m and l < m:
                continue          # tuning: coefficients of eps^l in a_j vanish for l < m
            amps[j] += (rg.normal() + 1j * rg.normal()) * eps ** l
    a = np.abs(amps); ph = np.angle(amps)
    ep = trig(a, ph, deriv=1)
    e = trig(a, ph)
    mx = max(zeros(e - mu) for mu in np.linspace(e.min(), e.max(), 400)[1:-1])
    return zeros(ep), mx
for m in [1, 2, 3, 4, 5]:
    row = []
    for eps in [0.3, 0.1, 0.03, 0.01]:
        row.append(family_count(m, True, eps, seed=m))
    print(f"(iii) tuned to nu={m}: (#zeros eps', max_mu #Fermi pts) for eps=0.3,0.1,0.03,0.01:", row)
row = [family_count(4, False, eps, seed=11) for eps in [0.3, 0.1, 0.03, 0.01]]
print("(iii) untuned (nu=1):", row)

# (iv)
bad = 0
for t in range(200):
    m = rng.integers(1, 8); M = m + rng.integers(0, 10)
    amp = np.zeros(M + 1); amp[m:] = rng.normal(size=M + 1 - m); ph = rng.uniform(0, 2 * np.pi, M + 1)
    bad += zeros(trig(amp, ph)) < 2 * m
print("(iv) Sturm-Hurwitz, 200 random cases, violations:", bad)
