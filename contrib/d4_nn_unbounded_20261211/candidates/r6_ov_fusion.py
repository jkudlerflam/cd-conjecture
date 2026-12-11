"""r6_ov_fusion: best letter-changing structure of the exhaustive Krylov search (overlap_r6/construction,
class A8): four mobile, pairwise-passing labels that are protected for every configuration of <= 2 objects,
but NOT for 3 objects.  COUNTER-EXAMPLE CONTROL (shows how the pair-level loophole closes).
Claude Opus 5.5 for Sal Pace, 2026-12-11.  NOT a growing-c candidate.

bond(t=1, tf=1, ta=1, tb=1, s=-1, e=None) -> 16 x 16 real symmetric, basis |a> (x) |b>, index 4*a + b.
Local states: 0 = vacuum, 1 = carrier (commutes with everything), 2, 3 = immobile 'halves' (fuse: 23 <-> 01).
  h = -t  (|01><10| + h.c.)                       carrier hops through vacuum
      -tf (|23><01| + |23><10| + h.c.) * s          fusion: a (2,3) pair <-> carrier + vacuum (both orders)
      -tf (|32><01| + |32><10| + h.c.)
      -t  (|23><32| + h.c.)
      -ta (|12><21| + h.c.)                         carrier passes 2
      -tb (|13><31| + h.c.)                         carrier passes 3
      + diag(e) (optional 16 diagonal energies; O(t))
Move classes: {01,10,23,32}, {12,21}, {13,31}.  Monoid  < 0,1,2,3 | 01=10=23=32, 12=21, 13=31 >.
Labels (search output): '12', '13', '122', '133' (mobile; pairwise passing; all <= 2-object configurations in
distinct Krylov sectors, L = 7).  Additive invariants: n2 - n3 and n1 + n3 (rank 2), so 4 labels cannot be
independent: {12, 12, 133} and {13, 13, 122} lie in the SAME Krylov sector (L = 10, verify_hits.py):
three-object content transfer.  [numerical + proved by the invariant count]
"""
import numpy as np


def bond(t=1.0, tf=1.0, ta=1.0, tb=1.0, s=-1, e=None):
    h = np.zeros((16, 16))
    I = lambda a, b: 4 * a + b
    def hop(p, q, amp):
        h[p, q] += amp; h[q, p] += amp
    hop(I(0, 1), I(1, 0), -t)
    for p in (I(2, 3), I(3, 2)):
        for q in (I(0, 1), I(1, 0)):
            hop(p, q, -tf * s)
    hop(I(2, 3), I(3, 2), -t)
    hop(I(1, 2), I(2, 1), -ta)
    hop(I(1, 3), I(3, 1), -tb)
    if e is not None:
        h += np.diag(e)
    return h
