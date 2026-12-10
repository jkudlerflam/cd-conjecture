"""Admissible jets: add extra microscopic jets, cancel the induced one-body terms at orders 3,4,5
with one-body counterterms (u,t,f,scalar at the same order), and check the hierarchy survives."""
import numpy as np
from micro import staged, add_jets, default_jets, ring, bond4, maxabs, microscopic
from scipy import sparse

CT = [('u', 1.), ('t', 1.), ('t', 1j), ('f', 1.), ('f', 1j), ('s', 1.)]
_cache = {}


def ct_ops(L):
    if L not in _cache:
        ops = []
        for key, val in CT:
            if key == 's':
                ops.append(sparse.identity(1 << L, dtype=complex, format='csr')*L)
            else:
                ops.append(ring(L, bond4(**{key: val})))
        _cache[L] = ops
    return _cache[L]


def fit(L, target, rows, cols):
    ops = ct_ops(L)
    Mt = np.asarray(target).ravel()
    cols_ = [np.asarray(op[rows][:, cols].toarray()).ravel() for op in ops]
    A = np.array(cols_).T
    Ar = np.vstack([A.real, A.imag]); br = np.concatenate([Mt.real, Mt.imag])
    c, *_ = np.linalg.lstsq(Ar, br, rcond=None)
    res = float(np.abs(A @ c - Mt).max(initial=0))
    return c, res


def counter(c):
    d = {}
    for (key, val), x in zip(CT, c):
        d[key] = d.get(key, 0) - x*val
    return d


def admissible(L, q, extra, verbose=False, fit6=False):
    J = add_jets(default_jets(q), extra)
    o0 = staged(L, default_jets(q), 5)
    rep = {}
    # order 3 on P2
    o = staged(L, J, 5, stop2=True)
    rep['order1_on_P'] = o['order1_on_P']
    rep['order2_on_P_change'] = maxabs(o['S'][0] - o0['S'][0]) if len(o['P']) == len(o0['P']) else 1e9
    if rep['order1_on_P'] > 1e-9 or rep['order2_on_P_change'] > 1e-9:
        rep['ok'] = False
        return J, rep
    c, rep['res3'] = fit(L, o['K'][1], o['P2'], o['P2'])
    J = add_jets(J, {3: counter(c)}); rep['ct3'] = c.tolist()
    o = staged(L, J, 5, stop2=True)
    # order 4: rows P2 cols P4(default) must vanish
    P4 = o0['P4']
    c, rep['res4'] = fit(L, o['K'][2][:, np.searchsorted(o['P2'], P4)], o['P2'], P4)
    J = add_jets(J, {4: counter(c)}); rep['ct4'] = c.tolist()
    o = staged(L, J, 5, stop2=True)
    lead = o['K'][2]; k4 = np.flatnonzero(np.abs(lead).max(axis=1) < 1e-9)
    rep['P4_same'] = bool(len(k4) == len(o0['P4']) and (o['P2'][k4] == o0['P4']).all())
    rem = np.setdiff1d(np.arange(len(o['P2'])), k4)
    rep['order4_removed_min_eig'] = float(np.linalg.eigvalsh(lead[np.ix_(rem, rem)]).min())
    if not rep['P4_same'] or rep['order4_removed_min_eig'] < 1e-9:
        rep['ok'] = False
        return J, rep
    o = staged(L, J, 5)
    rep['P2_same'] = bool(len(o['P2']) == len(o0['P2']) and (o['P2'] == o0['P2']).all())
    rep['P4_same'] = bool(len(o['P4']) == len(P4) and (o['P4'] == P4).all())
    if not rep['P4_same']:
        return J, rep
    rep['order3_on_P2'] = maxabs(o['K'][1])
    c, rep['res5'] = fit(L, o['F'][1], P4, P4)
    J = add_jets(J, {5: counter(c)}); rep['ct5'] = c.tolist()
    o = staged(L, J, 5)
    rep['order4_on_P4'] = maxabs(o['F'][0]); rep['order5_on_P4'] = maxabs(o['F'][1])
    rep['min_gap2'] = o['min_gap2']; rep['min_gap4'] = o['min_gap4']
    rep['ok'] = max(rep['res3'], rep['res4'], rep['res5'], rep['order4_on_P4'], rep['order5_on_P4']) < 1e-8
    if fit6 and rep['ok']:
        o6 = staged(L, J, 6); d6 = staged(L, default_jets(q), 6)
        diff = o6['F'][2] - d6['F'][2]
        c, rep['res6_after_onebody_fit'] = fit(L, diff, P4, P4)
        J = add_jets(J, {6: counter(c)}); rep['ct6'] = c.tolist()
        o6 = staged(L, J, 6)
        rep['order6_change_after_fit'] = maxabs(o6['F'][2] - d6['F'][2])
    return J, rep
