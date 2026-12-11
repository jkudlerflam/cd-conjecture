"""Adversary: order-g^6 (lambda^2 g^6 = t^16) pair-return junction H6 = -(VRVRVRS)^T R (VRVRVRS),
computed with the same exact machinery as coefficient_check.py, to test whether the t^14 parity
term (numerics/README.md item 1) is the leading term of a controlled series at t ~ 1e-4."""
import sys, json, time
from pathlib import Path
from fractions import Fraction
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "d8_microscopic_matching_20261207"))
import coefficient_check as cc
t0 = time.time()
F = lambda q: float(Fraction(int(q.numerator), int(q.denominator)))
W = cc.PhysicalWords()
t, s0, s2 = cc.tree_prediction()
T00 = abs(F(t[0, 0]))
s = cc.sources()
z1 = W.apply_inverse(s); y = W.convert(z1)            # V R S
z2 = W.apply_inverse(y); zz = W.convert(z2)           # V R V R S
h4 = -cc.gram(zz, W.apply_inverse(zz))
assert cc.gram(z2, zz) == cc.fmpq_mat(cc.DIM, cc.DIM)  # odd order vanishes
z3 = W.apply_inverse(zz); w = W.convert(z3)           # V R V R V R S
h5 = cc.gram(zz, W.apply_inverse(w))                   # order g^5, should vanish
h6 = -cc.gram(w, W.apply_inverse(w))
B = ["".join(map(str, b)) for b in cc.BITS]
def summary(h):
    d = {B[i]: F(h[i, i]) / T00 for i in range(16)}
    base = d["0000"]
    off = max(abs(F(h[i, j])) / T00 for i in range(16) for j in range(16) if i != j)
    return dict(scalar=base, right={k: d["00" + k] - base for k in ("01", "10", "11")},
                left={k: d[k + "00"] - base for k in ("01", "10", "11")},
                connected_1010=d["1010"] - d["1000"] - d["0010"] + base, max_offdiag=off)
out = dict(units="|T00| (band units); H_k multiplies t^(k-2) relative to the t^12 band",
           h5_is_zero=all(h5[i, j] == 0 for i in range(16) for j in range(16)),
           H4=summary(h4), H6=summary(h6), runtime_s=time.time() - t0)
print(json.dumps(out, indent=1))
json.dump(out, open(HERE / "g6_check.json", "w"), indent=1)
