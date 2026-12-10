"""Energy-dependent effective Hamiltonian on the final space P4, Hermitian to a given order.

F(e) = Schur complement of (H - eps^6 e) onto P4 = eps^4 sum_j eps^j F_j(e).
We verify F_0 = F_1 = 0 (orders 4, 5), F linear in e up to the requested order,
write F = eps^6 [A(eps) - e B(eps)], and return h_j (order 6+j) of
H_eff = Y A Y with Y B Y = 1 (Y = B^{-1/2} as a formal series)."""
import numpy as np
from micro import hierarchy, maxabs


def dense(M):
    return M.toarray() if hasattr(M, 'toarray') else np.asarray(M)


def heff(L, J, order, check_quadratic=True):
    w0, F0, info = hierarchy(L, J, order, energy=0.)
    w1, F1, _ = hierarchy(L, J, order, energy=1.)
    assert (w0 == w1).all()
    F0 = [dense(f) for f in F0]; F1 = [dense(f) for f in F1]
    n = order - 4 + 1
    assert len(F0) == n
    A = [F0[j] for j in range(2, n)]            # order 6+i
    B = [-(F1[j]-F0[j]) for j in range(2, n)]
    if check_quadratic:
        w2, F2, _ = hierarchy(L, J, order, energy=2.)
        F2 = [dense(f) for f in F2]
        info['e_quadratic'] = max(maxabs(F2[j]-F0[j]-2*(F1[j]-F0[j])) for j in range(n))
    info['F4'] = maxabs(F0[0]); info['F5'] = maxabs(F0[1])
    info['F_e_dependence_order4_5'] = max(maxabs(F1[0]-F0[0]), maxabs(F1[1]-F0[1]))
    d = A[0].shape[0]; I = np.eye(d)
    info['B6_minus_1'] = maxabs(B[0]-I)
    info['metric_norms'] = [maxabs(b) for b in B[1:]]
    # Y series
    K = len(A)
    Bs = B
    Y = [I]
    for m in range(1, K):
        rest = np.zeros((d, d), complex)
        for i in range(m+1):
            for j in range(m+1-i):
                k = m-i-j
                if (i == m and j == 0) or (k == m and j == 0):
                    continue
                if i < len(Y) and k < len(Y):
                    rest += Y[i] @ Bs[j] @ Y[k]
        Y.append(-rest/2)
    h = []
    for m in range(K):
        s = np.zeros((d, d), complex)
        for i in range(m+1):
            for j in range(m+1-i):
                s += Y[i] @ A[j] @ Y[m-i-j]
        h.append(s)
    info['herm_err'] = [maxabs(x-x.conj().T) for x in h]
    return w0, h, A, B, info
