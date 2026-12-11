"""Shared helpers for the order-4 loophole construction.
Reuses the exchange_order code (micro.py, jets.py, classify.py) read-only."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
EXO = os.path.join(HERE, '../../qubit_mobile_labels_20261210/exchange_order')
sys.path.insert(0, EXO)
import numpy as np
from scipy import sparse
from micro import (staged, add_jets, default_jets, ring, bond4, maxabs, microscopic, schur, schur_block)
from jets import ct_ops, CT

M_OF = {1: 4, 3: 3}


def popcount(s):
    return bin(int(s)).count('1')


def fit_onebody(L, target, rows, cols, sel_r=None, sel_c=None):
    """Least-squares one-body counterterm (u,t,f,s) fit of target[rows,cols] (index arrays into P-space words).
    sel_r/sel_c: optional boolean masks restricting which rows/cols enter the fit."""
    ops = ct_ops(L)
    T = np.asarray(target)
    if sel_r is not None:
        T = T[np.ix_(sel_r, sel_c)]; rows = rows[sel_r]; cols = cols[sel_c]
    A = np.array([np.asarray(op[rows][:, cols].toarray()).ravel() for op in ops]).T
    b = T.ravel()
    c, *_ = np.linalg.lstsq(np.vstack([A.real, A.imag]), np.concatenate([b.real, b.imag]), rcond=None)
    return c, float(np.abs(A @ c - b).max(initial=0))


def counter(c):
    d = {}
    for (key, val), x in zip(CT, c):
        d[key] = d.get(key, 0) - x*val
    return d


def to_P2(L, J, order=5):
    """staged up to P2; returns dict with P,S (orders 2.. on P), P2, K (orders 2.. on P2)."""
    return staged(L, J, order, stop2=True)


def onP(L, J, order):
    """Order-1.. operators on the blockade space P (first Schur stage only)."""
    H = microscopic(L, J, order)
    d0 = np.asarray(H[0].diagonal()).real
    keep = np.flatnonzero(np.abs(d0) < 1e-9)
    S = schur(H, keep)
    return np.arange(1 << L)[keep], [s.toarray() if sparse.issparse(s) else np.asarray(s) for s in S]


def ct2(L, q, J, ref=None):
    """One-body (u2,t2,f2,s) counterterm making the order-2 operator on P equal to the default one.
    Returns (J', residual): residual > 0 means the change is not one-body."""
    J0 = default_jets(q)
    P0, S0 = onP(L, J0, 2) if ref is None else ref
    P, S = onP(L, J, 2)
    assert (P == P0).all()
    a, b = J[1].get('a', 0), J[1].get('b', 0)
    lam = abs(a - b)**2/4      # gap-2 penalty scales as |a-b|^2/2 (default 2)
    c, res = fit_onebody(L, S[2] - lam*S0[2], P, P)
    return add_jets(J, {2: counter(c)}), res, maxabs(S[1])


def prepare(L, q, extra, ct4=True, ref_order=5, do_ct2=False):
    """Add extra jets to the default branch, check order-1/2 on P unchanged, cancel the order-3 operator on P2 by
    one-body counterterms (fit on all of P2), then cancel the one-body part of the order-4 operator on P2
    (fit on the N<=1 sector of P2 only, so that genuine many-body terms are not absorbed).
    Returns (J, o, rep) with o = staged(...,stop2=True) of the final J."""
    J0 = default_jets(q)
    J = add_jets(J0, extra)
    rep = {}
    if do_ct2:
        J, rep['res2'], rep['order1_on_P_pre'] = ct2(L, q, J)
    o0 = to_P2(L, J0, ref_order)
    o = to_P2(L, J, ref_order)
    rep['order1_on_P'] = o['order1_on_P']
    same = len(o['P']) == len(o0['P'])
    lam = abs(J[1].get('a', 0) - J[1].get('b', 0))**2/4
    rep['gap2_scale'] = lam
    rep['order2_on_P_change'] = maxabs(o['S'][0] - lam*o0['S'][0]) if same else 1e9
    rep['P2_same'] = bool(len(o['P2']) == len(o0['P2']) and (o['P2'] == o0['P2']).all())
    if rep['order1_on_P'] > 1e-9 or rep['order2_on_P_change'] > 1e-9 or not rep['P2_same']:
        rep['ok'] = False
        return J, o, rep
    P2 = o['P2']
    c, rep['res3'] = fit_onebody(L, o['K'][1], P2, P2)
    J = add_jets(J, {3: counter(c)}); rep['ct3'] = c.tolist()
    o = to_P2(L, J, ref_order)
    rep['order3_on_P2_after_ct'] = maxabs(o['K'][1])
    if ct4:
        nn = np.array([popcount(s) for s in P2])
        sel = nn <= 1
        c, rep['res4_N01'] = fit_onebody(L, o['K'][2], P2, P2, sel, sel)
        J = add_jets(J, {4: counter(c)}); rep['ct4'] = c.tolist()
        o = to_P2(L, J, ref_order)
    rep['ok'] = rep['res3'] < 1e-8
    return J, o, rep


def two_body_diag(L, P2, K4, maxgap=None):
    """order-4 diagonal entries of two-particle states {0,g} on P2, and off-diagonal row norms."""
    pos = {int(s): i for i, s in enumerate(P2)}
    out = {}
    for g in range(3, (L//2)+1):
        s = 1 | (1 << g)
        if s in pos:
            i = pos[s]
            out[g] = (float(K4[i, i].real), float(np.abs(K4[i]).sum() - abs(K4[i, i])))
    return out


def full(L, q, extra, order=6, ct5=True, ct6=False, do_ct2=True):
    """prepare() + full staged hierarchy to P4; one-body counterterm at order 5 (fit on all of P4) and
    optionally at order 6 (fit on N<=1 sector of P4, removes chemical potential, NN hop, source).
    Returns (J, o, rep) with o['P4'], o['F'] (F[j] = order 4+j on P4)."""
    J, o, rep = prepare(L, q, extra, do_ct2=do_ct2)
    if not rep['ok']:
        return J, None, rep
    o = staged(L, J, order)
    P4 = o['P4']; rep['P4_dim'] = len(P4); rep['min_gap4'] = o['min_gap4']
    rep['order4_on_P4'] = maxabs(o['F'][0])
    if ct5:
        c, rep['res5'] = fit_onebody(L, o['F'][1], P4, P4)
        J = add_jets(J, {5: counter(c)}); rep['ct5'] = c.tolist()
        o = staged(L, J, order)
    rep['order5_on_P4'] = maxabs(o['F'][1])
    if ct6:
        nn = np.array([popcount(s) for s in P4]); sel = nn <= 1
        c, rep['res6_N01'] = fit_onebody(L, o['F'][2], P4, P4, sel, sel)
        J = add_jets(J, {6: counter(c)}); rep['ct6'] = c.tolist()
        o = staged(L, J, order)
    return J, o, rep


def gaps_of(s, L):
    b = [j for j in range(L) if s >> j & 1]
    return [(b[(i+1) % len(b)] - b[i]) % L or L for i in range(len(b))] if b else []
