"""Adversary: Fermi points of the n=2 leading symbol as unit-circle roots of det h(z)=0 (z=e^{ik}),
computed with mpmath polyroots from the exact coefficient_check.json T, independent of rg_hf.py."""
import json, itertools
from pathlib import Path
from fractions import Fraction
import mpmath as mp
mp.mp.dps = 50
HERE = Path(__file__).resolve().parent
d = json.loads((HERE.parents[1] / "d8_microscopic_matching_20261207/coefficient_check.json").read_text())
T = [[mp.mpf(Fraction(x).numerator) / Fraction(x).denominator for x in row] for row in d["T"]]
s = abs(T[0][0]); b = [[x / s for x in r] for r in T]
u = mp.mpf(1) / 10**6; chi = mp.mpf(101) / 100 * u
# h(z) = z b + z^{-1} b^T + u I + i chi J ;  z^2 det h(z) is a quartic
def entry(r, c):  # coefficients of z*h_rc as poly [z^0, z^1, z^2]
    J = (c > r) - (c < r)
    return [b[c][r], u * (r == c) + 1j * chi * J, b[r][c]]
def mul(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q): out[i + j] += x * y
    return out
p = [x - y for x, y in zip(mul(entry(0, 0), entry(1, 1)), mul(entry(0, 1), entry(1, 0)))]
roots = mp.polyroots(p[::-1], maxsteps=200, extraprec=200)
ks = sorted(float(mp.arg(r)) for r in roots if abs(abs(r) - 1) < mp.mpf(10)**-30)
wrap = lambda x: (x + mp.pi) % (2 * mp.pi) - mp.pi
sums = [(float(wrap(ks[i] + ks[j])), (i, j)) for i in range(4) for j in range(i, 4)]
gaps = sorted((abs(float(wrap(a - c))), p1, p2) for (a, p1), (c, p2) in itertools.combinations(sums, 2))
out = dict(roots_moduli=[float(abs(r)) for r in roots], fermi_k=ks, smallest_pair_sum_gaps=gaps[:3])
print(json.dumps(out, indent=1)); json.dump(out, open(HERE / "pairsum_check.json", "w"), indent=1)
