import json, sys, numpy as np, scipy.sparse.linalg as sla
h = np.array(json.load(open('rand1_h.json')), float)
h = (h + h.T) / 2
d = 4; h4 = h.reshape(d, d, d, d)
TAU = np.roll(np.eye(4), 1, axis=0)
def apply(psi, L):
    psi = psi.reshape([d] * L); out = np.zeros_like(psi)
    for i in range(L):
        j = (i + 1) % L
        t = np.tensordot(h4, psi, axes=([2, 3], [i, j]))  # legs: o_i o_j rest...
        # move axes back
        rest = [a for a in range(L) if a not in (i, j)]
        order = [None] * L; order[i] = 0; order[j] = 1
        for n, a in enumerate(rest): order[a] = n + 2
        out += np.transpose(t, np.argsort(np.argsort(order)) if False else None) if False else np.moveaxis(t, [0, 1], [i, j]) if i < j else np.moveaxis(t, [0, 1], [i, j])
    return out.ravel()
def transl(psi, L):
    return np.moveaxis(psi.reshape([d] * L), 0, -1).ravel()  # site0->site L-1
def z4(psi, L):
    p = psi.reshape([d] * L)
    for i in range(L): p = np.moveaxis(np.tensordot(TAU, p, axes=([1], [i])), 0, i)
    return p.ravel()
L = int(sys.argv[1]); nev = int(sys.argv[2])
D = d ** L
op = sla.LinearOperator((D, D), matvec=lambda x: apply(np.asarray(x, float), L), dtype=float)
w, V = sla.eigsh(op, k=nev, which='SA', tol=1e-9)
o = np.argsort(w); w, V = w[o], V[:, o]
# resolve momentum/Z4 within degenerate blocks
res = []
i = 0
while i < nev:
    j = i
    while j + 1 < nev and abs(w[j + 1] - w[i]) < 1e-6: j += 1
    B = V[:, i:j + 1].astype(complex)
    T = B.conj().T @ np.column_stack([transl(B[:, a], L) for a in range(B.shape[1])])
    Zm = B.conj().T @ np.column_stack([z4(B[:, a], L) for a in range(B.shape[1])])
    # simultaneous diag: diag T + small*Z
    ev, U = np.linalg.eig(T + 0.0123 * Zm)
    for a in range(B.shape[1]):
        u = U[:, a]; t = u.conj() @ T @ u / (u.conj() @ u); z = u.conj() @ Zm @ u / (u.conj() @ u)
        res.append((w[i], round(float(np.angle(t) / (2 * np.pi) * L), 3), round(float(np.angle(z) / (np.pi / 2)), 3)))
    i = j + 1
E0 = w[0]
print('L', L, 'E0', E0, 'e0', E0 / L)
for e, k, q in res: print(f'{e:.8f} dE*L={L*(e-E0):.4f} n_k={k} Z4q={q}')
