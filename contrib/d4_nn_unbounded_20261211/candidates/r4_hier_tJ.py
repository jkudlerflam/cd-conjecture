"""r4_hier_tJ: literal d = 4 nearest-neighbour bonds with a tunable charge/label VELOCITY HIERARCHY.
Workstream signs_r4/hierarchy (../signs_r4/hierarchy/README.md).  Claude Opus 5.5 for Sal Pace, 2026-12-11.
CONTROL / calibrator for the "slow labels" question, not a family with growing c (n <= 3 at d = 4).

bond(n=3, J=..., t=1, mu=0, stat='fermi')  ->  16 x 16, basis |a> (x) |b>, index 4*a + b (a at x, b at x+1).
Local basis: 0 = hole, 1..n = object carrying label a (n = 3 uses all four states; n = 2 leaves state 3 inert
and unreachable, i.e. it is the SU(2) t-J chain with an inert spectator state that the ground state never uses
when mu < 0 is not applied to it -- we give state 3 an on-site energy +10 for n = 2).

  h = -t sum_a (|0 a><a 0| + h.c.)                 label-blind hard-core hopping (charge velocity ~ 2t sin(pi rho))
      + J sum_{a,b>=1} (|b a><a b| - |a b><a b|)    = J (P - 1) on occupied pairs: SU(n) superexchange
      - (mu/2)(n_x + n_{x+1})
The J (P - 1) term is what U -> infinity SU(n) Hubbard gives at order 4t^2/U (J = 2t^2/U per pair, in this
normalisation) once double occupancy is projected out: like labels cannot share a site (Pauli), so like
neighbours get no virtual-hop energy, unlike neighbours do.  This is the Hubbard-type exclusion of
labels_r3/obstruction OB1 compressed to point objects.

stat: on an OPEN chain a nearest-neighbour hard-core chain has no fermion signs (objects never pass).  On a ring
the boundary hop of a fermion picks up (-1)^(N-1); the ring ED drivers in ../signs_r4/hierarchy apply that twist
themselves, so the bond is the same for both statistics.

HIERARCHY: J/t is the ratio of label (spin) velocity to charge velocity: v_label ~ (2 pi / n) J rho_eff,
v_charge ~ 2 t sin(pi rho).  The question studied is whether J/t -> 0 at fixed n removes the label central
charge n - 1 (it does not, see README), and what length scale is needed to see it.
EXPECTED c: n (1 charge + n - 1 label), generic incommensurate filling, any J > 0 [recalled/heuristic; numerics
in ../signs_r4/hierarchy].  At J = 0 the ground state is n^N-fold degenerate (no CFT).
"""
import numpy as np


def bond(n=3, J=0.1, t=1.0, mu=0.0, stat='fermi'):
    assert n in (2, 3)
    d = 4
    h = np.zeros((16, 16))
    idx = lambda a, b: d * a + b
    for a in range(1, n + 1):
        h[idx(0, a), idx(a, 0)] += -t
        h[idx(a, 0), idx(0, a)] += -t
        for b in range(1, n + 1):
            h[idx(b, a), idx(a, b)] += J      # swap
            h[idx(a, b), idx(a, b)] += -J
    for a in range(d):
        for b in range(d):
            na = 1.0 if 1 <= a <= n else 0.0
            nb = 1.0 if 1 <= b <= n else 0.0
            h[idx(a, b), idx(a, b)] += -(mu / 2) * (na + nb)
    if n == 2:  # inert, energetically excluded 4th state
        for a in range(d):
            h[idx(3, a), idx(3, a)] += 5.0
            h[idx(a, 3), idx(a, 3)] += 5.0
    return h


def charges(n=3):
    """Conserved U(1) charges (d x n): number of each label."""
    q = np.zeros((4, n), int)
    for a in range(1, n + 1):
        q[a, a - 1] = 1
    if n == 2:
        q = np.zeros((4, 3), int); q[1, 0] = 1; q[2, 1] = 1; q[3, 2] = 1
    return q
