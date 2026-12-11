"""n=3 spot check: |T00| from the certified transfer() of d8_wall_band_20261204/check_finite.py (not the junction code),
and the tier-0 W read off the stored model_wall_n3.json monomials; E_0 abs = W*|T00| should equal the n=2 value
7.96837e-28 from the older n=2 code (vcheck_n2old.py), and W should equal 5.612e14."""
import sys, json, mpmath
from pathlib import Path
C = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(C / "d8_wall_band_20261204"))
from flint import fmpq
from check_finite import transfer
T = transfer(3, 4096, walk=fmpq(1, 8))
T00 = abs(T[0, 0]); fl = lambda q: float(mpmath.mpf(int(q.p))/int(q.q))
d = json.load(open(C / "d8_fragility_20261211/vertices/model_wall_n3.json"))
print("|T00| transfer():", fl(T00), " json abs_T00:", d["abs_T00_str"][:20])
H = d["H4_normal_ordered_over_absT00"]; n = 3
get = lambda S, Sp: sum(c for s, sp, c in H if s == S and sp == Sp)
W1, W2, W12 = get([n], [n]), get([n+1], [n+1]), get([n, n+1], [n, n+1])
print("coef n_R0 = %.6e, n_R1 = %.6e, n_R0 n_R1 = %.6e (expect W, W, -2W)" % (W1, W2, W12))
print("E_0/|T00| = %.4e ; E_0 abs = %.6e (n=2 old code: 7.968367e-28)" % (W1, W1*fl(T00)))
print("cross hop c+_L0 c_R0 coef:", get([0], [n]), get([n], [0]))
