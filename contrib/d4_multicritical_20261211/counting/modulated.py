"""Modulated and dipole charges freeze a d=4 NN chain (README claim M1).

Solves, over all 256 real parameters of a Hermitian bond h on C^4 (x) C^4, the linear equations
  [ sum_i h_{i,i+1}, Q ] = 0  on a ring (or open chain) of length L,
for Q = sum_j w^j q_j (both Q and Q^+ conserved, as for any Hermitian H) and compares the solution
space with  C(q) + Tel + const,  C(q) = {h : [h, q(x)1] = [h, 1(x)q] = 0} (q conserved site by site),
Tel = telescoping terms x(x)1 - 1(x)x (H = 0 on a ring).
Cases: ring L=3, w = e^{2 pi i/3}; ring L=4, w = i; controls w = 1 (uniform) and w = -1 (staggered) at L=4;
open chain L=4 with charge and dipole sum_j j q_j both conserved.
q: generic Hermitian (non-diagonal), diag(0,0,1,1), diag(0,1,2,3).
Runtime: ~1-2 min.
"""
import numpy as np
from numpy.linalg import matrix_rank
from param_count import herm_basis, vec
rng = np.random.default_rng(5)
d = 4
I4 = np.eye(4)
HB = herm_basis(16)


def embed(op2, i, j, L):
    """two-site operator on sites i, j (j = i+1 mod L) of an L-site chain, dense."""
    T = op2.reshape(d, d, d, d)
    full = np.zeros([d] * (2 * L), complex)
    # build via einsum on identity
    eye = np.eye(d ** L).reshape([d] * (2 * L))
    letters = 'abcdefghijklmnopqrstuvwx'
    out = list(letters[:L]); inn = list(letters[L:2 * L])
    newi, newj = 'y', 'z'
    sub_in = inn.copy(); sub_in[i] = newi; sub_in[j] = newj
    expr = f"{out[i]}{out[j]}{newi}{newj},{''.join(out[:])}{''.join(sub_in)}->{''.join(out)}{''.join(inn)}"
    # T[o_i o_j, n_i n_j] * delta(out_rest, in_rest) with the active legs contracted with identity
    expr = f"{out[i]}{out[j]}{newi}{newj},{''.join(sub_in)}{''.join(inn)}->{''.join(out)}{''.join(inn)}"
    # identity with first index set = sub_in (other legs equal to out) : use eye on remaining
    return None


def site_op(o, j, L):
    mats = [I4] * L; mats[j] = o
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


def bond_op(h, i, L):
    """h on sites (i, i+1 mod L)."""
    j = (i + 1) % L
    if j == i + 1:
        return np.kron(np.kron(np.eye(d ** i), h), np.eye(d ** (L - i - 2)))
    # wrap bond (L-1, 0): permute with a cyclic shift
    D = d ** L
    idx = np.arange(D)
    dig = np.array(np.unravel_index(idx, [d] * L))
    sh = np.roll(dig, 1, axis=0)          # site s -> s+1
    pidx = np.ravel_multi_index(sh, [d] * L)
    P = np.zeros((D, D)); P[pidx, idx] = 1
    hb = bond_op(h, L - 2, L)             # on (L-2, L-1)
    return P @ hb @ P.T  # moves (L-2,L-1) -> (L-1,0)


def solution_dim(L, Qs, ring=True):
    nb = L if ring else L - 1
    cols = []
    for M in HB:
        H = sum(bond_op(M, i, L) for i in range(nb))
        cols.append(np.concatenate([vec(H @ Q - Q @ H) for Q in Qs]))
    A = np.array(cols).T
    s = np.linalg.svd(A, compute_uv=False)
    return int((s < 1e-9 * s[0]).sum()) + max(0, len(HB) - len(s))


def reference_dim(q):
    """dim of C(q) + Tel + const (as real subspace of bonds)."""
    A = np.array([np.concatenate([vec(np.kron(q, I4) @ M - M @ np.kron(q, I4)),
                                  vec(np.kron(I4, q) @ M - M @ np.kron(I4, q))]) for M in HB]).T
    u, s, vt = np.linalg.svd(A)
    r = int((s > 1e-9 * s[0]).sum())
    C = vt[r:]                                       # coefficient vectors of C(q)
    Cm = [vec(sum(c[i] * HB[i] for i in range(256))) for c in C]
    tel = [vec(np.kron(x, I4) - np.kron(I4, x)) for x in herm_basis(4)]
    return matrix_rank(np.array(Cm + tel + [vec(np.eye(16))]).T, 1e-8), len(C)


def rh(n):
    M = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); return (M + M.conj().T) / 2


if __name__ == "__main__":
    qs = {"generic Hermitian": rh(4), "diag(0,0,1,1)": np.diag([0, 0, 1, 1.]).astype(complex),
          "diag(0,1,2,3)": np.diag([0, 1, 2, 3.]).astype(complex)}
    for name, q in qs.items():
        ref, dc = reference_dim(q)
        print(f"q = {name}: dim C(q) = {dc}, dim C(q)+Tel+const = {ref}")
        for L, w in [(3, np.exp(2j * np.pi / 3)), (4, 1j)]:
            Q = sum(w ** j * site_op(q, j, L) for j in range(L))
            print(f"   ring L={L}, w={np.round(w,3)}: solution dim = {solution_dim(L, [Q])}")
        for L, w in [(4, 1.0), (4, -1.0)]:
            Q = sum(w ** j * site_op(q, j, L) for j in range(L))
            print(f"   control ring L={L}, w={w:+.0f}: solution dim = {solution_dim(L, [Q])}")
        L = 4
        Q0 = sum(site_op(q, j, L) for j in range(L)); Q1 = sum(j * site_op(q, j, L) for j in range(L))
        print(f"   open L=4, charge + dipole: solution dim = {solution_dim(L, [Q0, Q1], ring=False)}"
              f"  (charge only: {solution_dim(L, [Q0], ring=False)})")
