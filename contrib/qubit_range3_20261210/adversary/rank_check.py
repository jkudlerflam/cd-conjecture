"""Adversary: independent Jacobian rank of h -> ring spectra (own code).
For a simple level of a translation-invariant ring, psi is a momentum eigenstate, so
d lambda = N Tr(dh rho_{01}(psi)) (Hellmann-Feynman + translation). Also: finite-difference cross-check at small d,
several random points, single ring sizes, and the threshold the range bound needs.
usage: python3 rank_check.py d N1,N2,... [seed]"""
import sys, json, time
import numpy as np

def ring(h, d, N):
    D = d**N
    H = np.zeros((D, D), complex)
    h4 = h.reshape(d, d, d, d)
    for k in range(N):
        a, b = k, (k+1) % N
        # apply h to sites a,b as a dense operator via einsum on the identity
        I = np.eye(D).reshape([d]*N + [D])
        letters = 'abcdefghijklmnop'[:N]
        out = list(letters); out[a] = 'x'; out[b] = 'y'
        expr = 'xy%s%s,%sZ->%sZ' % (letters[a], letters[b], ''.join(letters), ''.join(out))
        H += np.einsum(expr, h4, I).reshape(D, D)
    return H

def jac_rows(h, d, N):
    H = ring(h, d, N); w, V = np.linalg.eigh(H)
    psi = V.T.reshape(d**N, d*d, d**(N-2)) if N > 2 else V.T.reshape(d**N, d*d, 1)
    rho = psi @ psi.conj().transpose(0, 2, 1)       # rho_{01}, rows: <x|rho|x'>
    # d lambda = N * sum_{x,x'} dh_{x' x} rho_{x x'}: as a real functional on Hermitian dh, coordinates
    # dh = sum of real symmetric + i antisymmetric parts; use rho^T flattened real/imag
    G = N * rho.transpose(0, 2, 1)
    rows = np.concatenate([G.real.reshape(len(G), -1), G.imag.reshape(len(G), -1)], 1)
    gaps = np.diff(w)
    return w, rows, float(gaps.min())

def hermitian_basis(d):
    n = d*d; B = []
    for i in range(n):
        for j in range(i, n):
            E = np.zeros((n, n), complex); E[i, j] = E[j, i] = 1; B.append(E)
            if i != j:
                E = np.zeros((n, n), complex); E[i, j] = 1j; E[j, i] = -1j; B.append(E)
    return B

def run(d, Ns, seed):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(d*d, d*d)) + 1j*rng.normal(size=(d*d, d*d)); h = (X + X.conj().T)/2
    rows = []; info = {}
    for N in Ns:
        t = time.time(); w, R, g = jac_rows(h, d, N); rows.append(R)
        info[N] = dict(dim=d**N, min_spacing=g, sec=round(time.time()-t, 1))
    M = np.concatenate(rows); M /= np.linalg.norm(M, axis=1, keepdims=True)
    s = np.linalg.svd(M, compute_uv=False)
    # rank with several tolerances, and the largest ratio gap
    ranks = {tol: int((s > s[0]*tol).sum()) for tol in (1e-4, 1e-6, 1e-9, 1e-12)}
    ratios = s[:-1] / np.maximum(s[1:], 1e-300); kgap = int(np.argmax(ratios[:min(len(ratios), d**4+5)])) + 1
    return dict(d=d, Ns=Ns, seed=seed, expected=d**4-2*d*d+2, ranks_by_tol={str(k): v for k, v in ranks.items()},
                largest_gap_at=kgap, s_at=float(s[kgap-1]), s_after=float(s[kgap]) if kgap < len(s) else None,
                info=info)

def fd_check(d, N, seed=0):
    """finite-difference Jacobian of sorted ring eigenvalues in a Hermitian basis; compare rank with HF."""
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(d*d, d*d)) + 1j*rng.normal(size=(d*d, d*d)); h = (X + X.conj().T)/2
    B = hermitian_basis(d); eps = 1e-6
    J = np.array([(np.linalg.eigvalsh(ring(h+eps*E, d, N)) - np.linalg.eigvalsh(ring(h-eps*E, d, N)))/(2*eps) for E in B]).T
    w, R, g = jac_rows(h, d, N)
    # HF prediction in the same basis: Tr(E G) with G = N rho^T ... compute directly
    H = ring(h, d, N); w, V = np.linalg.eigh(H)
    psi = V.T.reshape(d**N, d*d, -1); rho = psi @ psi.conj().transpose(0, 2, 1)
    Jhf = np.array([[N*np.trace(E @ r).real for E in B] for r in rho])
    s = np.linalg.svd(J, compute_uv=False)
    return dict(d=d, N=N, fd_vs_hf_maxerr=float(abs(J - Jhf).max()), fd_rank=int((s > s[0]*1e-6).sum()))

if __name__ == '__main__':
    if sys.argv[1] == 'fd':
        print(json.dumps(fd_check(int(sys.argv[2]), int(sys.argv[3])))); sys.exit()
    d = int(sys.argv[1]); Ns = [int(x) for x in sys.argv[2].split(',')]; seed = int(sys.argv[3]) if len(sys.argv) > 3 else 7
    print(json.dumps(run(d, Ns, seed)), flush=True)
