"""Spectral parameter counting lower bound on the range of an exact qubit compiler.

R_d = rank of the Jacobian of h -> (ring spectra of the parent, several N) at a random complex bond h
(Hellmann-Feynman: d lambda_j = Tr(dh * sum_k rho_{k,k+1}(psi_j)) for simple eigenvalues).
Expected maximum d^4 - 2 d^2 + 2 (U(d) gauge and telescoping terms removed).
Qubit side: one-site-invariant range-r qubit Hamiltonians on rings L>=r span at most 3*4^(r-1)+1 real
dimensions (4^r interactions minus the 4^(r-1)-1 telescoping ones).  If 3*4^(r-1)+1 + (#N + 1) < R_d
(the extra parameters allow a shift per ring size and one overall scale), Lebesgue-almost every bond on C^d
cannot be compiled exactly at range r.  Writes lower_bound.json.
"""
import numpy as np, json, sys, time

def ring(h, d, N):
    D = d**N
    h01 = np.kron(h, np.eye(d**(N-2))) if N > 2 else h.copy()
    idx = np.arange(D).reshape([d]*N)
    H = np.zeros((D, D), complex)
    for k in range(N):
        perm = np.moveaxis(idx, list(range(N)), [(t+k) % N for t in range(N)]).reshape(-1)
        # perm maps basis label in translated frame
        H += h01[np.ix_(np.argsort(perm), np.argsort(perm))] if k else h01
    return H

def grads(h, d, N):
    H = ring(h, d, N); H = (H + H.conj().T)/2
    w, V = np.linalg.eigh(H)
    D = d**N; G = np.zeros((D, d*d, d*d), complex)
    psi = V.T.reshape([D] + [d]*N)
    for k in range(N):
        ax = [0] + [1 + ((t+k) % N) for t in range(N)]
        p = np.transpose(psi, [0] + [1 + ((t - k) % N) for t in range(N)])  # move sites k,k+1 to front
        p = p.reshape(D, d*d, -1)
        G += p @ p.conj().transpose(0, 2, 1)
    gap = np.min(np.diff(w)) if D > 1 else 1.0
    return w, G, gap

def realvec(G):
    # Tr(X G) for Hermitian X: coordinates on real basis (Re part of all entries suffices: rank via real/imag)
    n = G.shape[1]
    return np.concatenate([G.real.reshape(len(G), -1), G.imag.reshape(len(G), -1)], 1)

def rank_d(d, Ns, seed=1):
    rng = np.random.default_rng(seed)
    A = rng.normal(size=(d*d, d*d)) + 1j*rng.normal(size=(d*d, d*d)); h = (A + A.conj().T)/2
    rows = []; info = {}
    for N in Ns:
        t = time.time(); w, G, gap = grads(h, d, N)
        rows.append(realvec(G)); info[N] = dict(dim=d**N, min_level_spacing=float(gap), sec=round(time.time()-t, 1))
    M = np.concatenate(rows, 0); M = M / np.linalg.norm(M, axis=1, keepdims=True)
    s = np.linalg.svd(M, compute_uv=False)
    tol = s[0]*1e-9; R = int((s > tol).sum())
    return R, s, info

if __name__ == '__main__':
    out = []
    plan = {2: [3, 5, 6], 3: [2, 3, 4, 5], 4: [2, 3, 4], 5: [2, 3, 4], 6: [2, 3, 4], 7: [2, 3, 4], 8: [2, 3, 4]}
    ds = [int(x) for x in sys.argv[1:]] or sorted(plan)
    for d in ds:
        R, s, info = rank_d(d, plan[d])
        expect = d**4 - 2*d*d + 2
        r = 1
        while 3*4**(r-1) + 1 + len(plan[d]) + 1 < R: r += 1
        res = dict(d=d, Ns=plan[d], rank=R, expected_max=expect, sv_at_rank=float(s[R-1]),
                   sv_after=float(s[R]) if R < len(s) else None, levels=info,
                   range_lower_bound=r)
        print(json.dumps(res), flush=True); out.append(res)
    json.dump(out, open('lower_bound_%s.json' % '_'.join(map(str, ds)), 'w'), indent=1)
