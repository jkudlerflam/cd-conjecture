import numpy as np
from ed import gaps, blockade

def in_P4(s, L, q, tuned=False):
    """occupation states of the final constrained space: q=1 gaps>=4 (tuned: >=3);
    q=3 gaps>=3 except 4 (tuned: >=3). Vacuum and N=1 included (N=1 gap is L)."""
    occ, g = gaps(int(s), L)
    if len(occ) <= 1:
        return True
    if q == 1:
        return min(g) >= (3 if tuned else 4)
    return min(g) >= 3 and (tuned or 4 not in g)

def cyc_order(s, L, m):
    """For N=3 with three distinct residues mod m: +1/-1 for the two cyclic orders, else 0."""
    occ, g = gaps(int(s), L)
    if len(occ) != 3:
        return 0
    r = [x % m for x in occ]
    if len(set(r)) < 3:
        return 0
    # canonical: rotate so smallest residue first, read cyclic order
    i = r.index(min(r)); w = r[i:]+r[:i]
    return 1 if w[1] < w[2] else -1
