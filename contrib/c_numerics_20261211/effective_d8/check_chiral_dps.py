"""Precision check of the chiral n=11 free entropies: same ring (N=1024) at dps 80 and 140."""
import numpy as np
from members import chiral
from free import projectors_member, entropies
m = chiral()
for dps in (80, 140):
    P = projectors_member(m, 1024, dps)
    print(dps, np.round(entropies(P, [1, 4, 16, 64]), 4), flush=True)
