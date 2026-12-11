"""Count unresolved features of P(k) on a ring grid: adjacent-k Frobenius jumps ||P(k+dk)-P(k)||_F above thresholds.
A genuine Fermi point gives a jump ~1; an unresolved avoided crossing also gives a jump ~1 (up to sqrt2)."""
import sys
import numpy as np
P = np.load(sys.argv[1])
d = np.linalg.norm(np.roll(P, -1, axis=0) - P, axis=(1, 2))
tr = np.real(np.einsum("kii->k", P))
fs = np.abs(np.roll(tr, -1) - tr) > 0.5
for thr in (0.1, 0.3, 0.7):
    print(sys.argv[1], "jumps >", thr, ":", int((d > thr).sum()), "of which at filling changes:", int(((d > thr) & fs).sum()))
print("median jump", np.median(d), "max", d.max())
