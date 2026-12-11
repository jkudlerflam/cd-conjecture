"""Numerical check of composite exchange gadgets in the full nested Schur hierarchy (default NN chain + pattern jets).

A pattern jet is amp * sum_x |out><in| on sites x+w0 .. x+w1 (full window pattern, all other window sites empty
in both in and out), plus h.c.  We check that the stage-1 operators S_k (k<=5) on the blockade space P are unchanged
(so P2, P4 and everything through order 5 are unchanged), then classify the change of the order-6 operator on P4.
Usage: python verify.py GADGET L"""
import os, sys, json, time
import numpy as np
from scipy import sparse
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'qubit_mobile_labels_20261210', 'exchange_order'))
import micro
from micro import default_jets, schur, maxabs
from classify import table, kind

# name: (q, [(order, amp, window(lo,hi), in_sites, out_sites), ...], expected)
GADGETS = {
    # level-0 heavy defect: c={0,5} -> r={-1..5} -> c'={-1,6}, E(r)=5 adjacent pairs? (r has 7 sites: -1..5 = 7 ones -> 6 pairs)
    'q3_heavy_R7': (3, [(3, 1.0, (-1, 5), [0, 5], [-1, 1, 2, 3, 4, 5]),
                        (3, 1.0, (1, 6), [1, 2, 3, 4, 5], [6])]),
    'q1_heavy_R8': (1, [(3, 1.0, (-2, 5), [0, 5], [-2, -1, 0, 1, 2]),
                        (3, 1.0, (-3, 4), [-2, -1, 0, 1, 2], [-3, 4])]),
    # level-2 (R') route: two eps^5 jets, c={0,5} -> r={-2,1} (gap 3) <- c'={-3,4}
    'q1_Rprime_R8': (1, [(5, 1.0, (-2, 5), [0, 5], [-2, 1]),
                         (5, 1.0, (-3, 4), [-3, 4], [-2, 1])]),
    # level-0 light defect (cross terms with F expected): c={0,5} -> r={-1,2,3,5} -> c'={-1,6}
    # level-1 (gap-2 shell) two eps^4 jets
    'q3_shell1_R6': (3, [(4, 1.0, (-1, 3), [0], [-1, 1, 3]),
                         (4, 1.0, (1, 6), [1, 3, 5], [6])]),
    'q1_shell1_R6': (1, [(4, 1.0, (0, 5), [0, 5], [0, 2, 4]),
                         (4, 1.0, (-3, 2), [0, 2], [-3])]),
    # level-0 light defect q=1
    'q1_light_R6': (1, [(3, 1.0, (0, 5), [0, 5], [0, 1, 4]),
                        (3, 1.0, (-3, 1), [0, 1], [-3])]),
    # level-2 route for the 0<->2 swap at q=1 (gap 6 <-> 6), R=7
    'q1_Rprime_swap02_R7': (1, [(5, 1.0, (0, 6), [0, 6], [0, 3]),
                                (5, 1.0, (-2, 4), [-2, 4], [0, 3])]),
    # clean range-6 gadget at q=1 found by gscan (light defect, jets at order 3)
    'q1_light_clean_R6': (1, [(3, 1.0, (-3, 2), [0], [-3, 1, 2]),
                              (3, 1.0, (1, 5), [1, 2, 5], [4])]),
    # clean range-6 gadget at q=3 found by gscan (NMAX=6): four-particle virtual block
    'q3_block_clean_R6': (3, [(3, 1.0, (-1, 4), [0], [-1, 1, 2, 3, 4]),
                              (3, 1.0, (1, 6), [1, 2, 3, 4, 5], [6])]),
    'q3_light_R5': (3, [(3, 1.0, (-1, 3), [0], [-1, 2, 3]),
                        (3, 1.0, (2, 6), [2, 3, 5], [6])]),
}


def pattern_op(L, amp, win, ins, outs):
    lo, hi = win
    s = np.arange(1 << L, dtype=np.int64)
    rows, cols = [], []
    for x in range(L):
        mask = 0; inb = 0; outb = 0
        for j in range(lo, hi + 1):
            mask |= 1 << ((x + j) % L)
        for j in ins:
            inb |= 1 << ((x + j) % L)
        for j in outs:
            outb |= 1 << ((x + j) % L)
        sel = (s & mask) == inb
        rows.append((s[sel] & ~mask) | outb); cols.append(s[sel])
    rows = np.concatenate(rows); cols = np.concatenate(cols)
    M = sparse.csr_matrix((np.full(len(rows), amp, complex), (rows, cols)), shape=(1 << L,) * 2)
    return (M + M.conj().T).tocsr()


def levels(H, tol=1e-9):
    """Stage-by-stage (diagonal leading blocks): returns S (on P), K (on P2), F (on P4) lists and word lists."""
    L = int(round(np.log2(H[0].shape[0])))
    d0 = np.asarray(H[0].diagonal()).real
    keep = np.flatnonzero(np.abs(d0) < tol)
    S = schur(H, keep); P = np.arange(1 << L)[keep]
    S = [s.toarray() if sparse.issparse(s) else np.asarray(s) for s in S]
    out = dict(P=P, S=S)
    lead = S[2]
    k2 = np.flatnonzero(np.abs(lead).max(axis=1) < tol)
    assert np.abs(lead - np.diag(np.diag(lead))).max() < tol
    K = schur([sparse.csr_matrix(s) for s in S[2:]], k2)
    K = [k.toarray() if sparse.issparse(k) else np.asarray(k) for k in K]
    P2 = P[k2]
    lead = K[2]
    assert np.abs(K[1]).max() < 1e-8, np.abs(K[1]).max()
    k4 = np.flatnonzero(np.abs(lead).max(axis=1) < tol)
    assert np.abs(lead - np.diag(np.diag(lead))).max() < tol
    F = schur([sparse.csr_matrix(k) for k in K[2:]], k4)
    F = [f.toarray() if sparse.issparse(f) else np.asarray(f) for f in F]
    out.update(K=K, P2=P2, F=F, P4=P2[k4])
    return out


def nb(s):
    return bin(int(s)).count('1')


def classify(words, D, L, m, tol=1e-9):
    res = {}
    for a, b in zip(*np.nonzero(np.abs(D) > tol)):
        na, nbb = nb(words[a]), nb(words[b])
        oa = [j for j in range(L) if words[a] >> j & 1]; ob = [j for j in range(L) if words[b] >> j & 1]
        if na != nbb:
            key = 'N%d->N%d' % (nbb, na)
        elif a == b:
            key = 'N%d_diag' % na
        elif sorted(x % m for x in oa) != sorted(x % m for x in ob):
            key = 'N%d_Na_changing' % na
        else:
            wa = tuple(x % m for x in oa); wb = tuple(x % m for x in ob)
            rot = lambda w: min(w[i:] + w[:i] for i in range(len(w)))
            key = 'N%d_%s' % (na, 'word_change' if rot(wa) != rot(wb) or na == 2 and wa != wb else 'residue_conserving')
        res[key] = res.get(key, 0) + 1
    return res


if __name__ == '__main__':
    name = sys.argv[1]; L = int(sys.argv[2])
    q, jets = GADGETS[name]; m = 4 if q == 1 else 3
    t0 = time.time()
    order = 6
    H0 = micro.microscopic(L, default_jets(q), order)
    H1 = [h.copy() for h in H0]
    for (k, amp, win, ins, outs) in jets:
        H1[k] = (H1[k] + pattern_op(L, amp, win, ins, outs)).tocsr()
    a = levels(H0); b = levels(H1)
    rep = dict(name=name, q=q, L=L)
    rep['S_change_orders_1to5'] = [maxabs(b['S'][k] - a['S'][k]) for k in range(1, 6)]
    rep['P2_same'] = bool(np.array_equal(a['P2'], b['P2'])); rep['P4_same'] = bool(np.array_equal(a['P4'], b['P4']))
    rep['K_change_orders_3to5'] = [maxabs(b['K'][k] - a['K'][k]) for k in (1, 2, 3)]
    rep['F_change_orders_4to5'] = [maxabs(b['F'][k] - a['F'][k]) for k in (0, 1)]
    rep['F4_on_P4'] = maxabs(b['F'][0]); rep['F5_on_P4'] = maxabs(b['F'][1])
    D = b['F'][2] - a['F'][2]
    w = a['P4']
    rep['order6_change_classes'] = classify(w, D, L, m)
    T = table(w, D, L, N=2)
    rep['order6_two_body'] = {str(k): dict(kind=kind(k, m), mean=complex(np.mean(v)).real, imag=complex(np.mean(v)).imag,
                                           spread=float(np.ptp(np.real(v))), count=len(v)) for k, v in T.items()}
    T1 = table(w, D, L, N=1) if False else None
    n1 = np.array([nb(s) == 1 for s in w])
    rep['order6_change_N1_block_max'] = float(np.abs(D[np.ix_(n1, n1)]).max(initial=0))
    rep['time_s'] = time.time() - t0
    print(json.dumps(rep, indent=1))
    json.dump(rep, open('verify_%s_L%d.json' % (name, L), 'w'), indent=1)
