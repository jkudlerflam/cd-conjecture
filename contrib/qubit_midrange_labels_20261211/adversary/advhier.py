"""Adversary's own range-R jet builder + nested energy-dependent Schur hierarchy + des Cloizeaux H_eff.
Independent of construction/rmicro.py and ordercount/*.  Default NN jets taken from the earlier
(pre-midrange) verified chain micro.default_jets/microscopic (exchange_order/micro.py) -- only H_k of the
default chain is imported; all elimination code is written here.
Jet spec: list of (offsets, in_bits, out_bits, amp): sum_x amp |out><in| on sites x+offsets (other sites
untouched), plus h.c.  Hard-core bosons (qubits), no signs."""
import sys, os, numpy as np
from scipy import sparse
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '../../qubit_mobile_labels_20261210/exchange_order'))
import micro


def pattern_op(L, spec):
    dim = 1 << L
    s = np.arange(dim, dtype=np.int64)
    R, C, V = [], [], []
    for offs, inb, outb, amp in spec:
        for x in range(L):
            sites = [(x + o) % L for o in offs]
            assert len(set(sites)) == len(sites), 'window wraps onto itself'
            mask = 0; vin = 0; vout = 0
            for st, a, b in zip(sites, inb, outb):
                mask |= 1 << st; vin |= a << st; vout |= b << st
            sel = s[(s & mask) == vin]
            new = (sel & ~mask) | vout
            R += [new, sel]; C += [sel, new]
            V += [np.full(len(sel), amp, complex), np.full(len(sel), np.conj(amp), complex)]
    return sparse.csr_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), shape=(dim, dim))


NCAP = None   # if set: keep only microscopic states with N <= NCAP (exact for external N <= NCAP-4 at order 8
              # when every order-k vertex changes N by at most k; see REVIEW.md)


def build(L, q, extra, order, energy):
    """extra: {k: spec}; returns list of H_k (sparse) and the basis (state integers)."""
    H = micro.microscopic(L, micro.default_jets(q), order, energy)
    for k, spec in extra.items():
        H[k] = (H[k] + pattern_op(L, spec)).tocsr()
    basis = np.arange(1 << L)
    if NCAP is not None:
        pc = np.array([bin(i).count('1') for i in range(1 << L)])
        basis = basis[pc <= NCAP]
    out = []
    for h in H:   # all couplings used here are real: store real to halve memory
        assert h.nnz == 0 or np.abs(h.data.imag).max() < 1e-14
        hr = sparse.csr_matrix(h.real)
        out.append(hr[basis][:, basis].tocsr() if NCAP is not None else hr)
    return out, basis


def _schur_diag(Hs, keep):
    dim = Hs[0].shape[0]
    rem = np.setdiff1d(np.arange(dim), keep)
    d = np.asarray(Hs[0].diagonal()).real[rem]
    assert d.min() > 1e-9
    Di = sparse.diags(1 / d)
    A = [h[keep][:, keep] for h in Hs]; B = [h[rem][:, keep].tocsr() for h in Hs]
    Cm = [h[rem][:, rem].tocsr() for h in Hs]
    Hs.clear()
    X = [None]; S = [A[0].toarray()]
    for n in range(1, len(A)):
        r = B[n].copy()
        for k in range(1, n):
            r = r - Cm[k] @ X[n - k]
        X.append((Di @ r).tocsr())
        s = A[n].copy()
        for k in range(1, n):
            s = s - B[k].conj().T @ X[n - k]
        S.append(np.asarray(s.toarray()))
    return S


def _schur_dense(S, keep):
    n0 = S[0].shape[0]
    rem = np.setdiff1d(np.arange(n0), keep)
    assert np.abs(S[0][keep]).max(initial=0) < 1e-9
    D = S[0][np.ix_(rem, rem)]
    ev = np.linalg.eigvalsh(D); assert ev.min() > 1e-9, ev.min()
    Di = np.linalg.inv(D)
    A = [s[np.ix_(keep, keep)] for s in S]; B = [s[np.ix_(rem, keep)] for s in S]
    Cm = [s[np.ix_(rem, rem)] for s in S]
    X = [None]; out = [A[0]]
    for n in range(1, len(S)):
        r = B[n].copy()
        for k in range(1, n):
            r -= Cm[k] @ X[n - k]
        X.append(Di @ r)
        s = A[n].copy()
        for k in range(1, n):
            s -= B[k].conj().T @ X[n - k]
        out.append(s)
    return out, ev.min()


def hier(L, q, extra, order=8, energy=0.):
    H, basis = build(L, q, extra, order, energy)
    d0 = np.asarray(H[0].diagonal()).real
    keepP = np.flatnonzero(np.abs(d0) < 1e-9)
    S = _schur_diag(H, keepP)
    info = dict(o1=np.abs(S[1]).max())
    S = S[2:]                      # orders 2..order
    k2 = np.flatnonzero(np.abs(S[0]).max(axis=1) < 1e-9)
    K, g2 = _schur_dense(S, k2)
    info.update(o3=np.abs(K[1]).max(), gap2=g2)
    K = K[2:]                      # orders 4..
    k4 = np.flatnonzero(np.abs(K[0]).max(axis=1) < 1e-9)
    F, g4 = _schur_dense(K, k4)
    info.update(gap4=g4, F4=np.abs(F[0]).max(), F5=np.abs(F[1]).max(), dims=(len(keepP), len(k2), len(k4)))
    words = basis[keepP[k2][k4]]
    return words, F, info


def heff(L, q, extra, order=8):
    """des Cloizeaux-type symmetric H_eff coefficients h_j (order 6+j), from F(e) linear in e."""
    w0, F0, info = hier(L, q, extra, order, 0.)
    w1, F1, _ = hier(L, q, extra, order, 1.)
    assert (w0 == w1).all()
    A = F0[2:]; B = [-(F1[j] - F0[j]) for j in range(2, len(F0))]
    d = A[0].shape[0]; I = np.eye(d)
    info['B0-1'] = np.abs(B[0] - I).max()
    Y = [I]
    if len(B) > 1: Y.append(-B[1] / 2)
    if len(B) > 2: Y.append(-(B[2] + Y[1] @ B[1] + B[1] @ Y[1] + Y[1] @ Y[1]) / 2)
    h = []
    for mm in range(len(A)):
        s = np.zeros((d, d), complex)
        for i in range(mm + 1):
            for j in range(mm + 1 - i):
                s += Y[i] @ A[j] @ Y[mm - i - j]
        h.append(s)
    info['herm'] = [float(np.abs(x - x.conj().T).max()) for x in h]
    return w0, h, info


def occ(s, L):
    return [j for j in range(L) if (s >> j) & 1]


def cspan(sites, L):
    """minimal circular arc length (number of sites) containing all sites."""
    s = sorted(set(sites))
    if len(s) <= 1: return len(s)
    gaps = [(s[(i + 1) % len(s)] - s[i]) % L for i in range(len(s))]
    return L - max(gaps) + 1


def classify(words, D, L, m, Nmax=3, tol=1e-8):
    """Classify nonzero elements of D (on P4) for states with N<=Nmax.
    Returns dict category -> list of (|amp|, amp, N_in, N_out, span, in_occ, out_occ)."""
    cats = {}
    nw = len(words)
    N = np.array([bin(int(w)).count('1') for w in words])
    idx = np.flatnonzero(N <= Nmax)
    for j in idx:
        col = D[:, j]
        for i in np.flatnonzero(np.abs(col) > tol):
            if N[i] > Nmax or i < j: continue
            a, b = occ(int(words[j]), L), occ(int(words[i]), L)
            if i == j: cat = 'diag'
            elif N[i] != N[j]: cat = 'd_Nchanging'
            else:
                ca = np.bincount([x % m for x in a], minlength=m); cb = np.bincount([x % m for x in b], minlength=m)
                moved = set(a) ^ set(b)
                if (ca == cb).all():
                    cat = 'a_Na_conserving_offdiag'
                elif len(moved) == 2:
                    cat = 'b_onebody_residue_hop' + ('_pure' if N[j] == 1 else '_assisted')
                else:
                    cat = 'c_Na_changing_multibody'
            mv = sorted(set(a) ^ set(b))
            sp = cspan(mv, L) if mv else 0
            cats.setdefault(cat, []).append((abs(col[i]), complex(col[i]), int(N[j]), int(N[i]), sp, tuple(a), tuple(b), cspan(a + b, L)))
    return cats


def summarize(cats, Rmax=8):
    out = {}
    for c, lst in cats.items():
        big = [e for e in lst if e[4] > Rmax]
        out[c] = dict(n=len(lst), max=max(e[0] for e in lst),
                      n_span_gt_R=len(big), max_span_gt_R=max([e[0] for e in big], default=0.),
                      example=max(lst, key=lambda e: e[0])[5:], example_big=(max(big, key=lambda e: e[0])[4:] if big else None))
    return out


def irreducible(words, D, L, m, R=8, tol=1e-8, Nmax=2):
    """Part of D restricted to N<=2 external states that no translation-invariant range-R operator
    (compressed to P4) can produce.  Rules: (i) an element whose changed sites (moved/created/annihilated)
    span > R; (ii) an element where the changed sites span <= R but the full support (incl. a spectator)
    spans > R: compare with the same change without spectator (N one lower); the difference is irreducible.
    Returns list of (amp_irreducible, category, in_occ, out_occ)."""
    N = np.array([bin(int(w)).count('1') for w in words])
    index = {int(w): i for i, w in enumerate(words)}
    res = []
    for j in np.flatnonzero(N <= Nmax):
        for i in np.flatnonzero(np.abs(D[:, j]) > tol):
            if i == j or N[i] > Nmax: continue
            a, b = occ(int(words[j]), L), occ(int(words[i]), L)
            ch = sorted(set(a) ^ set(b)); spec = sorted(set(a) & set(b))
            if cspan(ch, L) > R:
                irr = abs(D[i, j])
            elif spec and cspan(a + b, L) > R:
                # remove spectators -> reference element
                # drop the spectators lying outside the smallest window around the changed sites one at a
                # time; take the smallest deviation over the choices (conservative: favours reducibility)
                irr = abs(D[i, j])
                for sp in spec:
                    ra = sum(1 << x for x in a if x != sp); rb = sum(1 << x for x in b if x != sp)
                    if ra in index and rb in index:
                        irr = min(irr, abs(D[i, j] - D[index[rb], index[ra]]))
            else:
                continue
            if irr < tol: continue
            if N[i] != N[j]: cat = 'N-changing'
            else:
                ca = np.bincount([x % m for x in a], minlength=m); cb = np.bincount([x % m for x in b], minlength=m)
                cat = 'Na-conserving' if (ca == cb).all() else ('Na-changing-1move' if len(ch) == 2 else 'Na-changing-2move')
            res.append((float(irr), cat + '_N%d->%d' % (N[j], N[i]), tuple(a), tuple(b)))
    return res


def irr_summary(res):
    out = {}
    for amp, cat, a, b in res:
        o = out.setdefault(cat, dict(n=0, max=0., ex=None))
        o['n'] += 1
        if amp > o['max']: o['max'] = amp; o['ex'] = (a, b)
    return out
