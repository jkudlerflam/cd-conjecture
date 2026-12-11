"""osr.py -- operator-Schmidt-rank bookkeeping for nearest-neighbour bonds.
resonant_r5/chainbound, Claude Opus 5.5 for Sal Pace, 2026-12-11.

Conventions (README section 1):
  h acts on C^d (x) C^d, basis |a>|b>, index d*a + b.
  r_full(h) = OSR of h as written.
  r_x(h)    = connected OSR: rank of the realignment R(h) after projecting vec(1) out on BOTH sides
              (removes constants and all one-site parts a(x)1, 1(x)b) -- same as signs_r4/antisym lemma A2.
  r_min(h)  = min OSR over the equivalences h -> h + a(x)1 - 1(x)a + const (which leave sum_j h_{j,j+1}
              unchanged on a ring): r_min = r_x + [traceless part of the total on-site term != 0].
Run: python osr.py   (prints the table of README section 1; < 5 s)
"""
import numpy as np
import sys, os

TOL = 1e-10


def realign(h, d):
    T = np.asarray(h, complex).reshape(d, d, d, d)          # (a', b', a, b)
    return T.transpose(0, 2, 1, 3).reshape(d * d, d * d)    # rows (a' a), cols (b' b)


def rank(M, tol=TOL):
    s = np.linalg.svd(M, compute_uv=False)
    return int((s > tol * max(1.0, s[0])).sum()) if s.size else 0


def r_full(h, d):
    return rank(realign(h, d))


def r_conn(h, d):
    R = realign(h, d)
    u = np.eye(d).reshape(-1) / np.sqrt(d)
    P = np.eye(d * d) - np.outer(u, u)
    return rank(P @ R @ P)


def onsite_total(h, d):
    """traceless total on-site operator s = a + b extracted from h (one-site parts)."""
    T = np.asarray(h, complex).reshape(d, d, d, d)
    a = np.einsum('ibjb->ij', T) / d          # tr_right h / d
    b = np.einsum('aiaj->ij', T) / d          # tr_left h / d
    s = a + b
    return s - np.trace(s) / d * np.eye(d)


def r_min(h, d):
    return r_conn(h, d) + (1 if np.abs(onsite_total(h, d)).max() > 1e-9 else 0)


# ---------------- standard bonds -----------------
X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1]).astype(complex)
I2 = np.eye(2)


def kron(*a):
    out = np.array([[1.0]], complex)
    for x in a:
        out = np.kron(out, x)
    return out


def site_op(op, k, m):
    """op on qubit k of an m-qubit site"""
    return kron(*[op if i == k else I2 for i in range(m)])


def bond_from_terms(terms, d):
    h = np.zeros((d * d, d * d), complex)
    for A, B in terms:
        h += np.kron(A, B)
    return h


def xx():
    return bond_from_terms([(X, X), (Y, Y)], 2), 2


def tfim(g=1.0):
    return bond_from_terms([(X, X), (g * Z, I2)], 2), 2


def xz():
    return bond_from_terms([(X, Z)], 2), 2


def heis():
    return bond_from_terms([(X, X), (Y, Y), (Z, Z)], 2), 2


def decoupled_xx(m):
    d = 2 ** m
    terms = []
    for k in range(m):
        terms += [(site_op(X, k, m), site_op(X, k, m)), (site_op(Y, k, m), site_op(Y, k, m))]
    return bond_from_terms(terms, d), d


def swap(n):
    P = np.zeros((n * n, n * n))
    for a in range(n):
        for b in range(n):
            P[n * b + a, n * a + b] = 1
    return P, n


def clock(n, g=1.0):
    S = np.roll(np.eye(n), 1, axis=0).astype(complex)
    w = np.exp(2j * np.pi / n)
    Zc = np.diag(w ** np.arange(n))
    return -bond_from_terms([(S, S.conj().T), (S.conj().T, S), (g * (Zc + Zc.conj().T), np.eye(n))], n), n


def spin_ops(s):
    m = np.arange(s, -s - 1, -1)
    d = len(m)
    Sp = np.zeros((d, d))
    for i in range(1, d):
        Sp[i - 1, i] = np.sqrt(s * (s + 1) - m[i] * (m[i] + 1))
    Sx = (Sp + Sp.T) / 2; Sy = (Sp - Sp.T) / 2j; Sz = np.diag(m)
    return Sx, Sy, Sz, d


def takhtajan_babujian():
    Sx, Sy, Sz, d = spin_ops(1)
    SS = sum(np.kron(A, A) for A in (Sx, Sy, Sz))
    return SS - SS @ SS, d


def hubbard_jw(nflav=2, U=4.0, t=1.0):
    """SU(nflav) Hubbard, Jordan-Wigner inside the site; bond = hopping (+ U on left site)."""
    m = nflav; d = 2 ** m
    sm = np.array([[0, 1], [0, 0]], complex)   # annihilator on |1> -> |0> with |0>=empty? use basis (empty, full) = (|0>,|1>)
    sm = np.array([[0, 1], [0, 0]], complex)
    Pz = np.diag([1., -1.])                     # parity (-1)^n per mode, basis (|0>=empty, |1>=full)
    c = []
    for k in range(m):
        c.append(kron(*([Pz] * k + [sm] + [I2] * (m - k - 1))))
    P = kron(*([Pz] * m))
    h = np.zeros((d * d, d * d), complex)
    for k in range(m):
        # c_k^dag(j) c_k(j+1) = c_k^dag P_j (x) c_k  (string across the site)
        h += -t * (np.kron(c[k].conj().T @ P, c[k]) + np.kron(P @ c[k], c[k].conj().T) * (-1) * (-1))
    # Hermitian completion check below fixes the sign convention
    h = (h + h.conj().T) / 2
    n_ops = [ck.conj().T @ ck for ck in c]
    Ntot = sum(n_ops)
    h += U * np.kron(Ntot @ Ntot / 2, np.eye(d))
    return h, d


def tJ_d4(n=3, J=0.3):
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'candidates'))
    import r4_hier_tJ
    return r4_hier_tJ.bond(n=n, J=J), 4


if __name__ == '__main__':
    rows = [
        ('XX  (X X + Y Y)', xx(), '1 [recalled]'),
        ('Heisenberg S=1/2', heis(), '1 [recalled]'),
        ('critical TFIM (XX + Z(x)1)', tfim(), '1/2 [recalled]'),
        ('XZ chain  sum X_j Z_{j+1}', xz(), '1/2 per sector (extensive degeneracy) [proved: Majorana map]'),
        ('2 decoupled XX', decoupled_xx(2), '2'),
        ('3 decoupled XX', decoupled_xx(3), '3'),
        ('SU(3) swap', swap(3), '2 [recalled]'),
        ('SU(4) swap', swap(4), '3 [recalled]'),
        ('SU(5) swap', swap(5), '4 [recalled]'),
        ('Z_6 clock (S S^dag + h.c. + g(Z+Z^dag))', clock(6), '1 in the BKT phase [recalled]'),
        ('Takhtajan-Babujian S=1', takhtajan_babujian(), '3/2 [recalled]'),
        ('SU(2) Hubbard (JW, U=4)', hubbard_jw(2), '2 away from half filling [recalled]'),
        ('SU(3) Hubbard (JW, U=4)', hubbard_jw(3), '3 away from 1/3 filling... [recalled]'),
        ('d=4 SU(3) t-J (candidates/r4_hier_tJ)', tJ_d4(3), '3 [hierarchy README]'),
    ]
    print(f"{'bond':45s} {'d':>3s} {'r_full':>6s} {'r_x':>4s} {'r_min':>5s}  c")
    for name, (h, d), c in rows:
        assert np.allclose(h, h.conj().T)
        print(f"{name:45s} {d:3d} {r_full(h, d):6d} {r_conn(h, d):4d} {r_min(h, d):5d}  {c}")
