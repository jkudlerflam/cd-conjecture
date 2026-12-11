import numpy as np
from hier import *

CT = [('u', 1.), ('t', 1.), ('t', 1j), ('f', 1.), ('f', 1j), ('s', 1.)]
_ops = {}
def ct_ops(L):
    if L not in _ops:
        _ops[L] = [ring_op(L, **{k: v}) for k, v in CT]
    return _ops[L]

def onebody_fit(L, M, words):
    """Fit M (on the space `words`) by one-body ops using only rows/cols with N<=1. Returns coeffs, residual op."""
    ops = ct_ops(L)
    nb = np.array([bin(int(w)).count('1') for w in words])
    sel = np.flatnonzero(nb <= 1)
    A = np.array([dense(op[words][:, words])[np.ix_(sel, sel)].ravel() for op in ops]).T
    y = dense(M)[np.ix_(sel, sel)].ravel()
    Ar = np.vstack([A.real, A.imag]); yr = np.concatenate([y.real, y.imag])
    c, *_ = np.linalg.lstsq(Ar, yr, rcond=None)
    fitted = sum(ci * dense(op[words][:, words]) for ci, op in zip(c, ops))
    res1 = np.abs(fitted[np.ix_(sel, sel)] - dense(M)[np.ix_(sel, sel)]).max()
    return c, dense(M) - fitted, res1

def counter(c):
    d = {}
    for (key, val), x in zip(CT, c):
        d[key] = d.get(key, 0) - x * val
    return d

def run(L, q, extra, order=4, P4_override=None, fix=(2, 3, 4)):
    """Add jets, then cancel one-body parts at orders in `fix` successively. Returns (J, hierarchy, report)."""
    J = merge(base_jets(q), extra)
    rep = {}
    o = hierarchy(L, J, 2, stage1_only=True)
    rep['S1'] = float(np.abs(o['S'][1]).max())
    if 2 in fix:
        c, r, rep['res1_2'] = onebody_fit(L, o['S'][2], o['P'])
        J = merge(J, {2: counter(c)})
        o0 = hierarchy(L, base_jets(q), 2, stage1_only=True)
        o = hierarchy(L, J, 2, stage1_only=True)
        rep['S2change'] = float(np.abs(o['S'][2] - o0['S'][2]).max()) if len(o['P']) == len(o0['P']) else 1e9
    if order >= 3 and 3 in fix:
        o = hierarchy(L, J, 3)
        c, r, rep['res1_3'] = onebody_fit(L, o['K'][3], o['P2'])
        rep['K3_manybody'] = float(np.abs(r).max())
        J = merge(J, {3: counter(c)})
    if order >= 4 and 4 in fix:
        o = hierarchy(L, J, 3)
        o = hierarchy(L, J, 4, P4_override=o['P2'])  # just to get K4
        c, r, rep['res1_4'] = onebody_fit(L, o['K'][4], o['P2'])
        J = merge(J, {4: counter(c)})
    o = hierarchy(L, J, order, P4_override=P4_override)
    return J, o, rep

def twobody(L, o, k=4, gaps=(3, 4, 5)):
    """Order-k elements of K on two-particle rows {0,g}: dict of nonzero entries."""
    P2 = o['P2']; idx = words_index(P2); K = dense(o['K'][k])
    out = {}
    for g in gaps:
        i = idx[two_particle(L, 0, g)]
        out[g] = {tuple(np.flatnonzero([(int(P2[j]) >> s) & 1 for s in range(L)])): complex(np.round(K[i, j], 8))
                  for j in np.flatnonzero(np.abs(K[i]) > 1e-9)}
    return out
