"""Own ring ED for d=4 NN bonds conserving sum of digits (Sz on spin-3/2, or any U(1) q=(0,1,2,3)-type
weight passed as 'charge'), ground state + ring entanglement S(l).  Adversary script, no teammate imports.
usage: python3 ring_ed.py MODEL PARAM L1 L2 ...   MODEL in {sp4 (h=P+lam K, PARAM=lam)}"""
import sys, time, json
import numpy as np, numba as nb
from scipy.sparse.linalg import eigsh, LinearOperator
from sp4ops import bond_lam

def build_basis(L, charge, Q):
    # all base-4 strings with sum charge[digit] == Q, sorted
    states = np.arange(4 ** L, dtype=np.int64)
    tot = np.zeros(4 ** L, dtype=np.int64)
    for j in range(L):
        tot += charge[(states >> (2 * j)) & 3]
    return states[tot == Q]

@nb.njit(parallel=True, cache=True)
def apply_H(x, y, basis, L, nnz_out, nnz_amp, nnz_cnt):
    n = basis.shape[0]
    for i in nb.prange(n):
        acc = 0.0
        s = basis[i]
        # y_i = sum_j H_ij x_j ; H symmetric real -> compute row via column action on s (h real symmetric)
        for j in range(L):
            k = (j + 1) % L
            a = (s >> (2 * j)) & 3; b = (s >> (2 * k)) & 3
            pin = 4 * a + b
            for t in range(nnz_cnt[pin]):
                po = nnz_out[pin, t]
                a2 = po // 4; b2 = po % 4
                s2 = s - (a << (2 * j)) - (b << (2 * k)) + (a2 << (2 * j)) + (b2 << (2 * k))
                idx = np.searchsorted(basis, s2)
                acc += nnz_amp[pin, t] * x[idx]
        y[i] = acc

def ground(h, L, charge, Q, k=2):
    assert np.allclose(h, h.T) and np.allclose(h.imag if np.iscomplexobj(h) else 0, 0)
    h = np.real(h)
    basis = build_basis(L, charge, Q)
    nnz_out = np.zeros((16, 16), np.int64); nnz_amp = np.zeros((16, 16)); nnz_cnt = np.zeros(16, np.int64)
    for pin in range(16):
        for po in range(16):
            if abs(h[po, pin]) > 1e-13:   # row-action: H_{s,s2} uses h[s-pair, s2-pair]; symmetric anyway
                nnz_out[pin, nnz_cnt[pin]] = po; nnz_amp[pin, nnz_cnt[pin]] = h[pin, po]; nnz_cnt[pin] += 1
    n = len(basis)
    def mv(x):
        x = np.ascontiguousarray(x.ravel()); y = np.empty_like(x)
        apply_H(x, y, basis, L, nnz_out, nnz_amp, nnz_cnt); return y
    op = LinearOperator((n, n), matvec=mv, dtype=float)
    w, v = eigsh(op, k=k, which='SA', tol=1e-11)
    o = np.argsort(w)
    return w[o], v[:, o], basis

def ring_entropies(vec, basis, L):
    full = np.zeros(4 ** L); full[basis] = vec
    S = []
    for l in range(1, L // 2 + 1):
        M = full.reshape(4 ** (L - l), 4 ** l)
        sv = np.linalg.svd(M, compute_uv=False); p = sv ** 2; p = p[p > 1e-16]
        S.append(float(-(p * np.log(p)).sum()))
    return S

if __name__ == "__main__":
    model, par = sys.argv[1], float(sys.argv[2]); Ls = [int(a) for a in sys.argv[3:]]
    charge = np.array([0, 1, 2, 3])
    out = {}
    for L in Ls:
        t0 = time.time()
        h = bond_lam(par)
        w, v, basis = ground(h, L, charge, 3 * L // 2)
        S = ring_entropies(v[:, 0], basis, L)
        out[L] = dict(E=w.tolist(), S=S, dim=len(basis), t=time.time() - t0)
        print(model, par, L, out[L], flush=True)
    json.dump(out, open(f"ring_{model}_{par:.4f}.json", "w"))
