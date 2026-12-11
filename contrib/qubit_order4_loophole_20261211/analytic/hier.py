"""Independent nearest-neighbour qubit ring + nested formal Schur hierarchy (analytic team).

Written from scratch (does not import exchange_order/micro.py). Same physical parameter names so the
results can be compared:
  bond (j,j+1):  v n n + u/2 (n_j + n_{j+1})
                 + [ t b_j b+_{j+1} + p b+_j b+_{j+1} + f/2 (b+_j + b+_{j+1})
                     + a n_j b+_{j+1} + b b+_j n_{j+1} + h.c. ]
  plus a scalar s*L.  H(eps) = sum_k eps^k H_k.
Bit j of the integer state = occupation of site j.
"""
import numpy as np
from scipy import sparse

KEYS = ('v', 'u', 't', 'p', 'f', 'a', 'b')


def ring_op(L, v=0., u=0., t=0., p=0., f=0., a=0., b=0., s=0.):
    """Ring sum of the bond, built by explicit action on basis states."""
    S = np.arange(1 << L, dtype=np.int64)
    R, C, V = [], [], []

    def emit(mask, newstates, amp):
        if amp == 0:
            return
        R.append(newstates[mask]); C.append(S[mask]); V.append(np.full(mask.sum(), amp, complex))

    diag = np.zeros(1 << L, complex) + s * L
    for j in range(L):
        k = (j + 1) % L
        nj = (S >> j) & 1; nk = (S >> k) & 1
        diag += v * nj * nk + u / 2 * (nj + nk)
        bj, bk = 1 << j, 1 << k
        # t b_j b+_k : particle j -> k ; h.c. k -> j
        emit((nj == 1) & (nk == 0), S ^ bj ^ bk, t)
        emit((nj == 0) & (nk == 1), S ^ bj ^ bk, np.conj(t))
        # p b+_j b+_k ; h.c.
        emit((nj == 0) & (nk == 0), S | bj | bk, p)
        emit((nj == 1) & (nk == 1), S & ~bj & ~bk, np.conj(p))
        # f/2 b+_j, f/2 b+_k ; h.c.
        emit(nj == 0, S | bj, f / 2); emit(nj == 1, S & ~bj, np.conj(f) / 2)
        emit(nk == 0, S | bk, f / 2); emit(nk == 1, S & ~bk, np.conj(f) / 2)
        # a n_j b+_k ; b b+_j n_k
        emit((nj == 1) & (nk == 0), S | bk, a); emit((nj == 1) & (nk == 1), S & ~bk, np.conj(a))
        emit((nk == 1) & (nj == 0), S | bj, b); emit((nk == 1) & (nj == 1), S & ~bj, np.conj(b))
    M = sparse.diags(diag).tocsr()
    if R:
        M = M + sparse.csr_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))),
                                  shape=(1 << L,) * 2)
    return M.tocsr()


def base_jets(q):
    """Default branch jets through order 4 (the resonant-liquid chain, alpha=beta=tau=0)."""
    return {0: dict(v=1.), 1: dict(a=1., b=-1.), 2: dict(u=2., t=-1., p=float(q)),
            4: dict(u=-(4 + 4 * q + 2 * q * q), t=2. + 2 * q, s=float(q * q))}


def merge(J, extra):
    out = {k: dict(d) for k, d in J.items()}
    for k, d in extra.items():
        out.setdefault(k, {})
        for key, val in d.items():
            out[k][key] = out[k].get(key, 0) + val
    return out


def series(L, J, order):
    return [ring_op(L, **J.get(k, {})) for k in range(order + 1)]


def dense(M):
    return M.toarray() if sparse.issparse(M) else np.asarray(M)


def schur_series(Hs, keep, diag_lead=True):
    """Formal series of the Schur complement onto `keep`.
    Hs[0] must vanish on keep rows/cols; its removed block is diagonal (sparse path) or PD dense.
    Uses G = (H_RR)^-1 B expansion: Y_n = D^-1 (B_n - sum_{k>=1} C_k Y_{n-k}),
    S_n = A_n - sum_{k>=1} B_k^dag Y_{n-k}."""
    n_all = Hs[0].shape[0]
    rem = np.setdiff1d(np.arange(n_all), keep)
    if diag_lead:
        d = np.real(np.asarray(Hs[0].diagonal()))[rem]
        assert d.min() > 1e-9
        Dinv = lambda X: sparse.diags(1 / d) @ X
        sub = lambda h, r, c: h.tocsr()[r][:, c]
    else:
        D = dense(Hs[0])[np.ix_(rem, rem)]
        ev = np.linalg.eigvalsh(D); assert ev.min() > 1e-9, ev.min()
        Di = np.linalg.inv(D)
        Dinv = lambda X: Di @ X
        sub = lambda h, r, c: dense(h)[np.ix_(r, c)]
    A = [sub(h, keep, keep) for h in Hs]
    B = [sub(h, rem, keep) for h in Hs]
    C = [sub(h, rem, rem) for h in Hs]
    Y = [None]
    S = [A[0]]
    for n in range(1, len(Hs)):
        r = B[n]
        for k in range(1, n):
            r = r - C[k] @ Y[n - k]
        Y.append(Dinv(r))
        s = A[n]
        for k in range(1, n):
            s = s - B[k].conj().T @ Y[n - k]
        S.append(dense(s))
    return S


def kernel_rows(M, tol=1e-9):
    return np.flatnonzero(np.abs(dense(M)).max(axis=1) < tol)


def hierarchy(L, J, order, tol=1e-9, P4_override=None, stage1_only=False):
    """Return dict with P, S (order k on P, index k), P2, K (order k on P2), P4, F (order k on P4).
    P4 = rows of K[4] that vanish identically (or P4_override list of words)."""
    H = series(L, J, order)
    d0 = np.real(H[0].diagonal())
    P = np.flatnonzero(np.abs(d0) < tol)
    S = schur_series(H, P)
    out = dict(P=P, S=S)
    if stage1_only:
        return out
    k2 = kernel_rows(S[2], tol)
    out['P2'] = P[k2]
    K = [None, None] + schur_series(S[2:], k2, diag_lead=False)  # K[n] = order n on P2
    out['K'] = K
    if order < 4:
        return out
    if P4_override is None:
        k4 = kernel_rows(K[4], tol)
    else:
        k4 = np.searchsorted(out['P2'], P4_override)
    out['P4'] = out['P2'][k4]
    rem = np.setdiff1d(np.arange(len(k2)), k4)
    out['gap4_min'] = float(np.linalg.eigvalsh(dense(K[4])[np.ix_(rem, rem)]).min()) if len(rem) else np.inf
    if out['gap4_min'] < 1e-9 and P4_override is None:
        out['F'] = None; out['bad'] = True
        return out
    if len(rem) == 0:
        F = list(K)
    else:
        F = [None] * 4 + schur_series(K[4:], k4, diag_lead=False)
    out['F'] = F
    return out


def words_index(words):
    return {int(w): i for i, w in enumerate(words)}


def two_particle(L, x, g):
    return (1 << (x % L)) | (1 << ((x + g) % L))
