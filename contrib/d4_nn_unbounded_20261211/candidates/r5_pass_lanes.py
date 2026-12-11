"""r5_pass_lanes: literal d = 4 nearest-neighbour bond for the "two-lane road" picture of resonant passing.
Workstream resonant_r5/passing (../resonant_r5/passing/README.md).  Claude Opus 5.5 for Sal Pace, 2026-12-11.
CONTROL that FAILS requirement (1): it is the natural two-lane road, and it shows how labels are lost.

bond(J=1, t=0.05, tperp=0.05, tdiag=0.05, U=20, s=-1) -> 16 x 16 real symmetric, basis |a> (x) |b>, index 4a + b.
Site = rung of a two-leg ladder of hard-core particles: a = n_top + 2 n_bot, i.e. 0 = empty, 1 = T (top),
2 = B (bottom), 3 = D (both).
  diagonal (classical face):  -J [n_t n_t' + n_b n_b' + n_t n_b' + n_b n_t']   leg AND diagonal attraction, equal
                              + (U/2)(n_t n_b + n_t' n_b')                     rung double occupancy penalised
  hops (label-blind):  -t     along each leg,  -tdiag  on both diagonals (top_x <-> bot_{x+1}, bot_x <-> top_{x+1}),
                       -tperp/2 on each rung (each rung is shared by two bonds), all multiplied by Jordan-Wigner
                       signs for s = -1 (zig-zag order top_x, bot_x, top_{x+1}, bot_{x+1}; s = +1: hard-core bosons).
Classical face (t -> 0, U -> inf): at most one particle per rung; a run of k nonempty rungs has energy -J(k-1)
WHATEVER its lane word, so every lane pattern of an object is degenerate: objects = runs, lane changes (rung hops)
are real first-order moves, exactly the "two-lane road".  Label = particle number k of a run (block length).
FIRST-ORDER DYNAMICS (README, lanes_checks.py): lane flips inside runs are resonant (each object is a free
paramagnet of lane variables); a particle at a run end hopping into a ONE-rung gap towards another run is
resonant (loses one bond, gains one): content transfer at first order; translation of an isolated run of length
k needs k virtual moves (order k).  So the leading label-changing process is content transfer, not passing.
EXPECTED c: no protected labels; not a candidate for growing c.
"""
import numpy as np


def _occ(a):
    return a & 1, (a >> 1) & 1


def bond(J=1.0, t=0.05, tperp=0.05, tdiag=0.05, U=20.0, s=-1):
    h = np.zeros((16, 16))
    # 4 fermion modes in zig-zag order: 0 = top_x, 1 = bot_x, 2 = top_{x+1}, 3 = bot_{x+1}
    def modes(a, b):
        ta, ba = _occ(a); tb, bb = _occ(b)
        return [ta, ba, tb, bb]
    def state(m):
        return 4 * (m[0] + 2 * m[1]) + (m[2] + 2 * m[3])
    for a in range(4):
        for b in range(4):
            m = modes(a, b); i = state(m)
            ta, ba, tb, bb = m
            h[i, i] += -J * (ta * tb + ba * bb + ta * bb + ba * tb) + 0.5 * U * (ta * ba + tb * bb)
            for (p, q, amp) in [(0, 2, -t), (1, 3, -t), (0, 3, -tdiag), (1, 2, -tdiag), (0, 1, -tperp / 2), (2, 3, -tperp / 2)]:
                if m[p] == 1 and m[q] == 0:       # c_q^dag c_p
                    n = list(m); n[p] = 0; n[q] = 1
                    lo, hi = min(p, q), max(p, q)
                    sign = (s ** sum(m[lo + 1:hi])) if s == -1 else 1
                    j = state(n)
                    h[j, i] += amp * sign; h[i, j] += amp * sign
    return h


def charges():
    """U(1): total particle number (d x 1)."""
    return np.array([[0], [1], [1], [2]])
