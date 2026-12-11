"""Adversary check of the 'odd right-cell parity' term in the n=2 order-g^4 junction H4.

Independent of numerics/extract_model.py: reads the 16 diagonal entries of
H4 = -(VRVRS)^T R (VRVRS) straight from coefficient_check.py (exact rationals),
fits them with f(N_L) + h(N_R) + connected remainder, and repeats the contraction with
each of the two source channels removed, to locate the mechanism.
"""
import sys, json
from pathlib import Path
from collections import defaultdict
from itertools import product
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "d8_microscopic_matching_20261207"))
import coefficient_check as cc
from fractions import Fraction

def F(q): return float(Fraction(int(q.numerator), int(q.denominator)))

words = cc.PhysicalWords()
t, s0, s2 = cc.tree_prediction()
T00 = abs(F(t[0, 0]))

def h4_from(src):
    x = words.apply_inverse(src); y = words.convert(x); z = words.apply_inverse(y)
    zz = words.convert(z)
    return -cc.gram(zz, words.apply_inverse(zz))

def diag_report(h4, label):
    d = {"".join(map(str, b)): F(h4[i, i]) / T00 for i, b in enumerate(cc.BITS)}
    base = d["0000"]
    rel = {k: v - base for k, v in d.items()}
    offmax = max(abs(F(h4[i, j])) / T00 for i in range(16) for j in range(16) if i != j)
    # right-cell parity amplitude and left-cell
    rp = {k: rel["00" + k] for k in ("00", "01", "10", "11")}
    lp = {k: rel[k + "00"] for k in ("00", "01", "10", "11")}
    return dict(label=label, H4_0000_over_T00=base, right_cell_dependence=rp,
                left_cell_dependence=lp, max_offdiag_over_T00=offmax)

full = cc.sources()
out = [diag_report(h4_from(full), "both source channels (physical)")]
for drop in (("XA", "B"), ("XB", "A")):
    src = defaultdict(dict)
    for (l, r), e in full.items():
        if (l[-1], r[0]) != drop:
            src[l, r] = dict(e)
    out.append(diag_report(h4_from(src), f"channel {drop} removed"))
# flip relative sign of the channels
src = defaultdict(dict)
for (l, r), e in full.items():
    sg = -1 if (l[-1], r[0]) == ("XB", "A") else 1
    src[l, r] = {c: sg * v for c, v in e.items()}
out.append(diag_report(h4_from(src), "relative channel sign flipped (unphysical test)"))
print(json.dumps(out, indent=1))
json.dump(out, open(HERE / "parity_check.json", "w"), indent=1)
