#!/usr/bin/env python3
"""Independent brute-force check of Theorem B (quantum matching-form bound) on small block codes.

For a block code C (isometry V: C^d -> (C^2)^l) and two adjacent blocks A,B (2l qubits), for every window
W = (last s qubits of A) u (first t qubits of B) we compute by linear algebra the space of ALL operators T on W with
[T (x) 1, P_A (x) P_B] = 0 and their logical actions V_AB^dag T V_AB. The smallest r such that the logical actions of
all windows with s+t <= r, together with M_d(x)1 + 1(x)M_d, span all of M_d(x)M_d is r_direct ("a generic bond can be
written as a sum of termwise-invariant range-r terms on two blocks").  Theorem B predicts r_direct >= 2l - c_pre - c_suf
>= l + ceil(log2 d), where c_pre / c_suf are the longest Knill-Laflamme-correctable prefix / suffix of the block.
We also test the lemma Lambda(T) in N_A(s) (x) N_B(t) (commutants of compressions from the complement).
Finally, for contrast, the same computation WITHOUT the invariance condition (compressions only), which shows the
loophole closed by the termwise-invariance hypothesis.
Run from repo root:  python3 contrib/qubit_range_shrink_20261211/encodings/qmatch_check.py   (about 1-3 min)
"""
import json, math
import numpy as np

rng = np.random.default_rng(7)
HERE = 'contrib/qubit_range_shrink_20261211/encodings/'


def rand_iso(n, d):
    q, _ = np.linalg.qr(rng.normal(size=(n, d)) + 1j * rng.normal(size=(n, d)))
    return q


def nullspace(M, tol=1e-9):
    if M.shape[0] == 0:
        return np.eye(M.shape[1])
    u, s, vh = np.linalg.svd(M, full_matrices=True)
    rank = int((s > tol * max(1, s[0] if len(s) else 1)).sum())
    return vh[rank:].conj().T


def rank(M, tol=1e-8):
    if M.size == 0:
        return 0
    s = np.linalg.svd(M, compute_uv=False)
    return int((s > tol * max(1, s[0])).sum())


def correctable(V, l, region):
    """KL erasure condition: V^dag F V proportional to identity for all F on region (list of qubits)."""
    d = V.shape[1]
    k = len(region)
    rest = [q for q in range(l) if q not in region]
    Vt = V.reshape([2] * l + [d]).transpose(region + rest + [l]).reshape(2 ** k, 2 ** (l - k), d)
    # reduced 'compression map': for matrix unit |a><b| on region: sum_r conj(V[a,r,i]) V[b,r,j]
    G = np.einsum('ari,brj->abij', Vt.conj(), Vt)
    for a in range(2 ** k):
        for b in range(2 ** k):
            X = G[a, b]
            if np.linalg.norm(X - np.trace(X) / d * np.eye(d)) > 1e-9:
                return False
    return True


def comp_space(V, l, region):
    """span of compressions V^dag F V for F on region, as list of d x d matrices."""
    d = V.shape[1]
    k = len(region)
    rest = [q for q in range(l) if q not in region]
    Vt = V.reshape([2] * l + [d]).transpose(region + rest + [l]).reshape(2 ** k, 2 ** (l - k), d)
    G = np.einsum('ari,brj->abij', Vt.conj(), Vt).reshape(-1, d, d)
    return G


def commutant_basis(mats, d):
    rows = [np.kron(m, np.eye(d)) - np.kron(np.eye(d), m.T) for m in mats]  # vec(XM - MX) row-major
    if not rows:
        return np.eye(d * d)
    return nullspace(np.vstack(rows))


def window_logicals(V, l, s, t, invariant=True):
    d = V.shape[1]
    D = d * d
    Vab = np.kron(V, V)  # 2^{2l} x d^2
    n2 = 2 ** (2 * l)
    P = Vab @ Vab.conj().T
    Q = np.eye(n2) - P
    p_, w_, q_ = 2 ** (l - s), 2 ** (s + t), 2 ** (l - t)
    Vt = Vab.reshape(p_, w_, q_, D)
    # columns indexed by matrix units (a,b) of T on W: X Vab = e_a (x) Vt[:, b, :, :]
    nT = w_ * w_
    if invariant:
        # condition 1: Q X Vab = 0 ; condition 2: Vab^dag X Q = 0
        cols1 = np.zeros((n2 * D, nT), complex)
        cols2 = np.zeros((D * n2, nT), complex)
        Q4 = Q.reshape(n2, p_, w_, q_)
        Vc = Vab.conj().reshape(p_, w_, q_, D)
        for a in range(w_):
            for b in range(w_):
                # X Vab where X = 1 (x) |a><b| (x) 1 : entries at (p,a,q) = Vt[p,b,q,:]
                Y = np.einsum('mpq,pqD->mD', Q4[:, :, a, :], Vt[:, b, :, :])
                cols1[:, a * w_ + b] = Y.reshape(-1)
                # Vab^dag X Q: rows D, cols n2 ; (Vab^dag X)[D, (p,b,q)] = conj(Vab[(p,a,q),D])
                Z = np.einsum('pqD,pqm->Dm', Vc[:, a, :, :], Q.reshape(p_, w_, q_, n2)[:, b, :, :])
                cols2[:, a * w_ + b] = Z.reshape(-1)
        N = nullspace(np.vstack([cols1, cols2]))
    else:
        N = np.eye(nT)
    # logical action of each basis element
    logs = []
    for k in range(N.shape[1]):
        T = N[:, k].reshape(w_, w_)
        XV = np.einsum('ab,pbqD->paqD', T, Vt).reshape(n2, D)
        logs.append((Vab.conj().T @ XV).reshape(-1))
    return np.array(logs).reshape(-1, D * D) if logs else np.zeros((0, D * D))


def local_span(d):
    out = []
    for a in range(d):
        for b in range(d):
            E = np.zeros((d, d)); E[a, b] = 1
            out.append(np.kron(E, np.eye(d)).reshape(-1))
            out.append(np.kron(np.eye(d), E).reshape(-1))
    return np.array(out)


def analyse(name, V, l, invariant=True, rmax=None):
    d = V.shape[1]
    c_pre = max([c for c in range(l + 1) if c == 0 or correctable(V, l, list(range(c)))])
    c_suf = max([c for c in range(l + 1) if c == 0 or correctable(V, l, list(range(l - c, l)))])
    pred = 2 * l - c_pre - c_suf
    rmax = rmax or 2 * l
    base = local_span(d)
    acc = [base]
    r_direct = None
    lemma_ok = True
    for r in range(2, rmax + 1):
        for s in range(1, r):
            t = r - s
            if s > l or t > l:
                continue
            L = window_logicals(V, l, s, t, invariant)
            acc.append(L)
            if invariant and len(L):
                NA = commutant_basis(comp_space(V, l, list(range(0, l - s))), d)
                NB = commutant_basis(comp_space(V, l, list(range(t, l))), d)
                # N_A (x) N_B basis (vec row-major of kron)
                NN = np.array([np.kron(NA[:, i].reshape(d, d), NB[:, j].reshape(d, d)).reshape(-1)
                               for i in range(NA.shape[1]) for j in range(NB.shape[1])])
                if rank(np.vstack([NN, L])) != rank(NN):
                    lemma_ok = False
        if rank(np.vstack(acc)) == d ** 4 and r_direct is None:
            r_direct = r
            break
    rec = dict(name=name, l=l, d=d, invariant=invariant, c_pre=c_pre, c_suf=c_suf, predicted_lower=pred,
               l_plus_log=l + math.ceil(math.log2(d)), r_direct=r_direct, lemma_ok=lemma_ok)
    print(rec, flush=True)
    return rec


def basis_code(words, l):
    V = np.zeros((2 ** l, len(words)), complex)
    for c, w in enumerate(words):
        V[int(w, 2), c] = 1
    return V


def main():
    out = []
    ket0 = np.array([1, 0], complex)
    plus = np.array([1, 1], complex) / np.sqrt(2)
    # l = 3 codes
    for d in (2, 3, 4):
        out.append(analyse('random l=3', rand_iso(8, d), 3))
        out.append(analyse('|0> (x) random(2q)', np.kron(ket0[:, None], rand_iso(4, d)), 3))
        out.append(analyse('random(2q) (x) |+>', np.kron(rand_iso(4, d), plus[:, None]), 3))
    out.append(analyse('classical 001,011,111', basis_code(['001', '011', '111'], 3), 3))
    out.append(analyse('classical 000,010,011 (data q1,q2)', basis_code(['000', '010', '011'], 3), 3))
    # entangled 3-dim code: random 2-qubit unitary on data of classical words
    U = rand_iso(4, 4)
    out.append(analyse('|0>(x)U(2q) d=3 (entangled data, correctable q0)', np.kron(ket0[:, None], U[:, :3]), 3))
    # 'noisy injective' code d=2 in l=2: compressions from each single qubit span M_2
    V = np.zeros((4, 2), complex); V[0, 0] = 1; V[1, 1] = V[2, 1] = V[3, 1] = 1 / np.sqrt(3)
    out.append(analyse('noisy d=2 l=2, invariant', V, 2))
    out.append(analyse('noisy d=2 l=2, compressions only (no invariance)', V, 2, invariant=False))
    out.append(analyse('random d=3 l=3, compressions only (no invariance)', rand_iso(8, 3), 3, invariant=False))
    # l = 4, d = 3 (two blocks = 8 qubits); limit window size to keep it cheap
    out.append(analyse('thermometer 0001,0011,0111', basis_code(['0001', '0011', '0111'], 4), 4, rmax=6))
    out.append(analyse('|0>(x)random(2q)(x)|0> l=4 d=3', np.kron(np.kron(ket0[:, None], rand_iso(4, 3)), ket0[:, None]), 4, rmax=6))
    out.append(analyse('|0>(x)random(3q) l=4 d=3', np.kron(ket0[:, None], rand_iso(8, 3)), 4, rmax=6))
    json.dump(out, open(HERE + 'qmatch_check.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
