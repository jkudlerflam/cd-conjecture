# Independent check: doubled ring with one swapped seam = ring of 2L; sharp-seam energy q_L = 2[tr(h s(x)s) - e_L] >= D(L).
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
rng = np.random.default_rng(7); d = 2
A = rng.normal(size=(d*d, d*d)) + 1j*rng.normal(size=(d*d, d*d)); h = (A + A.conj().T)/2
def op2(h, i, j, N):
    # two-site operator h on sites i,j of N sites (i != j), via permutation of a dense kron
    dims = [d]*N
    H = np.kron(h, np.eye(d**(N-2))).reshape([d]*(2*N))
    order = [i, j] + [k for k in range(N) if k not in (i, j)]
    perm = np.argsort(order)
    H = H.transpose(list(perm) + [N + p for p in perm])
    return H.reshape(d**N, d**N)
def ring(L): return sum(op2(h, k, (k+1) % L, L) for k in range(L))
L = 4
H2L = ring(2*L); EL_vals, EL_vecs = np.linalg.eigh(ring(L)); E2 = np.linalg.eigvalsh(H2L)
# doubled ring: copy 1 sites 0..L-1, copy 2 sites L..2L-1; replace bonds (L-1,0) and (2L-1,L) by (L-1,L) and (2L-1,0)
Hd = sum(op2(h, k, k+1, 2*L) for k in range(L-1)) + sum(op2(h, L+k, L+k+1, 2*L) for k in range(L-1))
Htw = Hd + op2(h, L-1, L, 2*L) + op2(h, 2*L-1, 0, 2*L)
print("spectrum(twisted doubled) vs spectrum(2L ring): max diff", np.abs(np.linalg.eigvalsh(Htw) - E2).max())
psi = EL_vecs[:, 0]; Om = np.kron(psi, psi)
E_seam = np.real(Om.conj() @ Htw @ Om); D = E2[0] - 2*EL_vals[0]; q = E_seam - 2*EL_vals[0]
# q from reduced density matrices
rho = np.outer(psi, psi.conj()).reshape([d]*L*2)
r2 = np.einsum('abxyABxy->abAB', rho.reshape(d,d,d,d,d,d,d,d)).reshape(d*d, d*d) if L == 4 else None
r1 = np.einsum('aAbB->aA', r2.reshape(d,d,d,d).transpose(0,2,1,3)).reshape(d,d) if False else np.trace(r2.reshape(d,d,d,d), axis1=1, axis2=3)
eL = np.real(np.trace(h @ r2)); b = np.real(np.trace(h @ np.kron(r1, r1)))
print(f"D = {D:.10f}, q_seam = {q:.10f}, 2(b - e) = {2*(b-eL):.10f}, D <= q: {D <= q + 1e-12}")
