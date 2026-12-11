"""Effective kink-liquid models for domain-wall-type labels (labels_r3/domain_types).

Claude Opus 5.5, 2026-12-11.

Two representations of a chain of q degenerate phases with conserved kink number.

* Domain (phi) representation: site variable phi_j in {0..q-1} = which phase site j is in.  A kink sits on bond
  (j, j+1) iff phi_j != phi_{j+1}.  The first-order effective dynamics of an on-site transverse term in the
  fixed-kink-number sector is a 3-site move phi_j -> phi_j' at fixed (phi_{j-1}, phi_{j+1}).
* Kink (s) representation: s_j = phi_{j+1} - phi_j mod q on bond j; s = 0 means no kink, s != 0 is a kink of
  type s.  A 3-site move of phi_j is a NN move of (s_{j-1}, s_j) -> (s_{j-1} + delta, s_j - delta).  Kink number
  = #(s != 0) is an on-site U(1) charge.  On a ring, phi <-> (s with sum s = 0 mod q, phi_0): q-to-1.

Kinds of kink dynamics (all with conserved kink number):
  'potts' : S_q-symmetric phases (q-state Potts / transverse field).  Every move phi_j -> b' that keeps the local
            kink number: (x, y) -> (x', y') with x + y = x' + y' mod q, same number of nonzeros.
            Hop: (0, y) <-> (y, 0).  Recolouring of a length-1 domain: (x, y) -> (x', y') both nonzero.
  'shift' : abelian Z_q phases with the deterministic passing rule phi_j -> phi_{j-1} + phi_{j+1} - phi_j, which is
            exactly the swap (s_{j-1}, s_j) -> (s_j, s_{j-1}).  Hop and passing are the same rule, so with equal
            amplitudes the kink chain is the SU(q) permutation chain on s (q flavours incl. 'no kink').

H = sign * ( t * sum(hops) + lam * sum(kink-kink moves) ).  sign = -1 is stoquastic (ferromagnetic label sector,
cf. obstruction O1); sign = +1 is the frustrated (antiferro) sign.
"""
import numpy as np


def kink_bond(q, kind='potts', t=1.0, lam=None, sign=+1.0):
    """q^2 x q^2 NN bond on kink variables s in Z_q (basis |x>|y>, index x*q+y)."""
    lam = t if lam is None else lam
    D = q * q
    h = np.zeros((D, D))
    for x in range(q):
        for y in range(q):
            nz = (x != 0) + (y != 0)
            for x2 in range(q):
                for y2 in range(q):
                    if (x2, y2) == (x, y):
                        continue
                    if kind == 'potts':
                        ok = ((x + y - x2 - y2) % q == 0) and ((x2 != 0) + (y2 != 0) == nz)
                    elif kind == 'shift':
                        ok = (x2, y2) == (y, x)
                    else:
                        raise ValueError(kind)
                    if not ok or nz == 0:
                        continue
                    amp = t if nz == 1 else lam
                    h[x2 * q + y2, x * q + y] = sign * amp
    assert np.allclose(h, h.T)
    return h


def phi_moves(q, kind, a, b, c):
    """Allowed new values b' of phi_j given (phi_{j-1}, phi_j, phi_{j+1}) = (a, b, c), kink number fixed."""
    k = (a != b) + (b != c)
    if kind == 'shift':
        b2 = (a + c - b) % q
        return [b2] if b2 != b else []
    return [b2 for b2 in range(q) if b2 != b and (a != b2) + (b2 != c) == k]


def phi_hamiltonian(q, L, N, kind='potts', t=1.0, lam=None, sign=+1.0):
    """Sparse 3-site effective H on a ring of L phi-sites restricted to kink number N.  Returns (H, configs)."""
    import itertools
    import scipy.sparse as sp
    lam = t if lam is None else lam
    confs = [c for c in itertools.product(range(q), repeat=L)
             if sum(c[j] != c[(j + 1) % L] for j in range(L)) == N]
    idx = {c: i for i, c in enumerate(confs)}
    rows, cols, vals = [], [], []
    for i, c in enumerate(confs):
        for j in range(L):
            a, b, cc = c[j - 1], c[j], c[(j + 1) % L]
            nkink = (a != b) + (b != cc)
            for b2 in phi_moves(q, kind, a, b, cc):
                new = list(c); new[j] = b2; new = tuple(new)
                amp = t if nkink == 1 else lam
                rows.append(idx[new]); cols.append(i); vals.append(sign * amp)
    H = sp.csr_matrix((vals, (rows, cols)), shape=(len(confs), len(confs)))
    return H, confs


def s_hamiltonian_full(h, q, L, N, zsum=0, twist=0):
    """Dense ring H from bond h on s-variables, restricted to #nonzero = N and sum s = zsum mod q.
    twist k: the wrap-around bond (L-1, 0) carries the phase w^(k*(x2-x)), w = exp(2 pi i/q): the Z_q flux
    sector k of the domain (phi) model (a move at phi-site 0 shifts the global offset phi_0)."""
    import itertools
    confs = [c for c in itertools.product(range(q), repeat=L)
             if sum(x != 0 for x in c) == N and sum(c) % q == zsum]
    idx = {c: i for i, c in enumerate(confs)}
    H = np.zeros((len(confs), len(confs)), complex)
    w = np.exp(2j * np.pi / q)
    T = h.reshape(q, q, q, q)
    for i, c in enumerate(confs):
        for j in range(L):
            j2 = (j + 1) % L
            x, y = c[j], c[j2]
            for x2 in range(q):
                for y2 in range(q):
                    v = T[x2, y2, x, y]
                    if v == 0:
                        continue
                    new = list(c); new[j] = x2; new[j2] = y2
                    ph = w ** (twist * (x2 - x)) if j == L - 1 else 1.0
                    H[idx[tuple(new)], i] += v * ph
    return H, confs


if __name__ == '__main__':
    # exact check: phi (3-site, domain) model == union over Z_q flux k of the s (NN, kink) model, sum s = 0 mod q
    import scipy.sparse.linalg as sla
    for kind in ('potts', 'shift'):
        for q, L, N in ((3, 6, 2), (3, 6, 4), (4, 6, 2), (4, 6, 4), (4, 6, 6), (5, 5, 4)):
            for sign in (+1, -1):
                Hp, cp = phi_hamiltonian(q, L, N, kind, sign=sign, lam=0.7)
                ep = np.sort(np.linalg.eigvalsh(Hp.toarray()))
                h = kink_bond(q, kind, lam=0.7, sign=sign)
                es_rep = []
                for k in range(q):
                    Hs, cs = s_hamiltonian_full(h, q, L, N, 0, twist=k)
                    es_rep += list(np.linalg.eigvalsh(Hs))
                es_rep = np.sort(es_rep)
                err = np.abs(ep - es_rep).max() if ep.size == es_rep.size else np.inf
                print(f'{kind:6s} q={q} L={L} N={N} sign={sign:+d}: dim phi={len(cp)} = q*{len(cs)} (union of q flux sectors)  max|dE|={err:.1e}')
