"""r5_pass_capmsg: literal d = 4 nearest-neighbour bond with EXACTLY protected, unbounded, mobile labels
(caps + messengers), and frozen label order.  Workstream resonant_r5/passing (../resonant_r5/passing/README.md).
Claude Opus 5.5 for Sal Pace, 2026-12-11.  CONTROL for requirement (1) [exact protection of a growing set]
and for the caterpillar question (a)/(b); it FAILS passing (labels never exchange order), so it has no growing c.

bond(t=1, tx=1, mu=2, s=+1) -> 16 x 16 real symmetric, basis |a> (x) |b>, index 4*a + b (a at x, b at x+1).
Local states: 0 = vacuum, 1 = C (cap), 2 = D (label letter / body), 3 = X (messenger).
  h = -t  (|X C><C 0| + |C 0><X C|)          right cap advances, emitting a messenger behind it
      -t  (|0 C><C X| + |C X><0 C|)          left cap retracts, absorbing a messenger (and reverse)
      -tx (|X D><D X| + |D X><X D|) * s      messenger crosses a body letter (s = -1: fermion-like sign)
      + (mu/2) (n_X(x) + n_X(x+1))           messenger chemical potential (mu per X on a ring)
Objects are C D^k C with messengers inside: an object is the segment between caps 2j-1 and 2j (caps are never
created, destroyed or reordered).  Exact conserved structure (Krylov, any amplitudes/signs): the sequence of
body counts (k_1, k_2, ...) of consecutive objects [proved: D never crosses C, X never crosses C, no rule creates
or destroys C or D; '0' never occurs inside an object, 'X' never outside].  So labels k in {0, 1, 2, ...} are an
unbounded protected set, each object moves (a messenger created at one end and absorbed at the other translates it
by one site), and the ORDER of labels is frozen (caps never cross): requirement "passing" fails by construction.
HIERARCHY: mu >> t: object hopping t_eff(k) = -t^2 tx^k / mu^(k+1) (order k+2, exponential in label size);
mu ~ t: messengers are real, motion is first order with velocity falling with k (see README, capmsg_checks.py).
EXPECTED c: label order frozen -> labels contribute no central charge (exponential degeneracy at the
label-blind level); not a candidate for growing c.
"""
import numpy as np

V, C, D, X = 0, 1, 2, 3


def bond(t=1.0, tx=1.0, mu=2.0, s=1):
    h = np.zeros((16, 16))
    I = lambda a, b: 4 * a + b
    def hop(a, b, c, d, amp):
        h[I(c, d), I(a, b)] += amp; h[I(a, b), I(c, d)] += amp
    hop(C, V, X, C, -t)
    hop(C, X, V, C, -t)
    hop(D, X, X, D, -tx * s)
    for a in range(4):
        for b in range(4):
            h[I(a, b), I(a, b)] += 0.5 * mu * ((a == X) + (b == X))
    return h


def charges():
    """U(1) charges (d x 3): number of caps, body letters, messengers is NOT conserved (only C, D)."""
    q = np.zeros((4, 2), int); q[C, 0] = 1; q[D, 1] = 1
    return q
