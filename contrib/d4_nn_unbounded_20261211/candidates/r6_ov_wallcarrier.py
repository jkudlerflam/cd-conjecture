"""r6_ov_wallcarrier: item-8 wall-delimited binary words with a free fermionic vacancy, in the O(t)-overlap
(Hubbard-type) regime.  CONTROL for overlap_r6/construction (../overlap_r6/construction/README.md).
Claude Opus 5.5 for Sal Pace, 2026-12-11.  NOT a growing-c candidate: it exhibits the exact dichotomy of
T1 (frozen order or leaking words) for the natural literal bond, non-perturbatively.

bond(t=1, tw=0.0, U=1.0, V=0.0, s=-1) -> 16 x 16 real symmetric, basis |a> (x) |b>, index 4*a + b.
Local states: 0, 1 = payload bits; 2 = wall; 3 = vacancy (hole; carries the fermionic sign).
  h = -t   sum_{x in 0,1,2} sigma_x (|3 x><x 3| + h.c.)    vacancy hops through every letter
                                                           (sigma_x = s for x = 2: wall-vacancy exchange sign;
                                                            sigma_x = 1 otherwise; signs do not change Krylov)
      -tw  sum_{x in 0,1}  (|2 x><x 2| + h.c.)             wall hops through a payload bit (letter-conserving)
      + U  |2 2><2 2|                                      wall-wall contact, O(t) (no hard constraint)
      + V  (|2 3><2 3| + |3 2><3 2|)                       wall-vacancy contact, O(t)
Objects: segments between consecutive walls ("2 w 2", w in {0,1}^s, the classical face of audit item 8),
dressed by vacancies.  Overlap = two walls adjacent (cost U) or a vacancy inside a word; all costs O(t).
Exact conserved structure (Krylov, any amplitudes and signs) [proved, overlap_r6/construction README R1/T1]:
  tw = 0: letters 0,1,2 never reorder; the squeezed {0,1,2}-word (vacancies deleted) is conserved, so every
          segment word w is protected exactly but the ORDER of segments is frozen (t-J_z / O1 'cannot pass');
  tw != 0: trace monoid with independence {3}x{0,1,2} and {2}x{0,1}: conserved = squeezed {0,1}-word and the
          number of walls only; walls slide through payload, so segment words are NOT conserved (bits move
          between neighbouring objects; the 'label' is only the global payload string).
Expected effective model: tw = 0: one free-fermion charge mode (vacancies) + frozen labels (extensive
degeneracy, c = 1 from the vacancies); tw != 0: charge + payload-string modes, no label liquid.  c <= 3.
"""
import numpy as np


def bond(t=1.0, tw=0.0, U=1.0, V=0.0, s=-1):
    h = np.zeros((16, 16))
    I = lambda a, b: 4 * a + b
    def hop(p, q, amp):
        h[p, q] += amp; h[q, p] += amp
    for x in (0, 1, 2):
        hop(I(3, x), I(x, 3), -t * (s if x == 2 else 1))
    for x in (0, 1):
        hop(I(2, x), I(x, 2), -tw)
    h[I(2, 2), I(2, 2)] += U
    h[I(2, 3), I(2, 3)] += V; h[I(3, 2), I(3, 2)] += V
    return h
