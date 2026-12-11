"""Spot check of vertices/ tier E_0 and the cross-junction hop -0.1256 using the OLDER, independent n=2 code
d8_microscopic_matching_20261207/coefficient_check.py (hard-coded N=2), re-parameterised to the walk-1/8 wall member
(D=4096, walk 1/8, termination 0).  Prints E_0 in absolute units (claimed n-independent 7.9684e-28) and in |T00| units
(claimed 3.335e7 at n=2), and the L0<->R0 hop / |T00| (claimed -0.1256)."""
import sys, time
from pathlib import Path
C = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(C / "d8_microscopic_matching_20261207"))
from flint import fmpq
import coefficient_check as cc
import mpmath
fl = lambda q: float(mpmath.mpf(int(q.p))/int(q.q))
cc.D, cc.WALK, cc.TERMINATION = 4096, fmpq(1, 8), 0
t0 = time.time()
words = cc.PhysicalWords()
s = cc.sources(); x = words.apply_inverse(s); y = words.convert(x); z = words.apply_inverse(y)
h2 = -cc.gram(y, z)
t, scalar0, scalar2 = cc.tree_prediction()
assert h2 == scalar2 * cc.ident(cc.DIM) + cc.quadratic_transfer(t)
zz = words.convert(z)
h4 = -cc.gram(zz, words.apply_inverse(zz))
T00 = abs(t[0, 0])
B = {''.join(map(str, b)): i for i, b in enumerate(cc.BITS)}   # bits L0 L1 R0 R1
d = lambda s: h4[B[s], B[s]]
# W(nR0 + nR1 - 2 nR0 nR1): cost of R0 != R1 at fixed left cell, averaged over left states
W = sum((d(l+'10') + d(l+'01') - d(l+'00') - d(l+'11'))/2 for l in ('00', '01', '10', '11'))/4
print("|T00| =", fl(T00))
print("E_0 abs =", fl(W), "  E_0/|T00| =", fl(W/T00))
hop = h4[B['1000'], B['0010']]
print("<1000|h4|0010>/|T00| (L0<->R0 hop, JW sign as stored) =", fl(hop/T00))
print("<0100|h4|0110>... other hop entries / |T00|:",
      [fl(h4[B[a], B[b]]/T00) for a, b in (('1001', '0011'), ('1100', '0110'), ('1101', '0111'))])
print("%.0fs" % (time.time()-t0))
