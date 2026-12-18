"""Canonical pin, all-word seam and pressure tests. NumPy only."""
import importlib.util
from itertools import product
from math import comb
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent.parent / 'thermal_ensemble_20261028'


def module(name):
    spec = importlib.util.spec_from_file_location(name, BASE / name / 'checks.py')
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


ensemble, exact = map(module, ('ensemble', 'exact'))


def new_map(words, M, q, entries):
    """Act on the ordered tuple of cells, never rotating a physical word."""
    cells = [ensemble.cells(w, q) for w in words]
    lookup = {x: i for i, x in enumerate(cells)}
    H = np.zeros((len(words), len(words)), complex)
    for idx, row in enumerate(cells):
        for j in range(M):
            k = (j+1) % M
            # Internal letter pairs, including a possible right shift of marker j.
            for i in range(len(row[j])-1):
                for c, e, a in entries[row[j][i:i+2]]:
                    out = list(row)
                    if i == 0 and c >= q:
                        out[j] = (e,)+out[j][2:]
                        out[j-1] = out[j-1]+(c,)
                    else:
                        out[j] = out[j][:i]+(c, e)+out[j][i+2:]
                    H[lookup[tuple(out)], idx] += a
            # Previous final symbol and the next marker. Both can be markers.
            for c, e, a in entries[row[j][-1], row[k][0]]:
                out = list(row)
                if e >= q:
                    out[j] = out[j][:-1]
                    out[k] = (c, e)+out[k][1:]
                else:
                    out[j] = out[j][:-1]+(c,)
                    out[k] = (e,)+out[k][1:]
                H[lookup[tuple(out)], idx] += a
    return H


def canonical():
    rng = np.random.default_rng(182626)
    n = mtests = 0
    defect = 0.
    for d, q, L in [(2, 1, 3), (2, 1, 7), (3, 1, 5), (3, 2, 5), (4, 2, 4),
                    (4, 3, 4), (4, 1, 4)]:
        h = ensemble.random_bond(d, q, rng)
        hops = np.array([(x < q) and (y >= q) for x, y in product(range(d), repeat=2)])
        back = np.array([(x >= q) and (y < q) for x, y in product(range(d), repeat=2)])
        for gamma in [0., .17, 1.]:
            g = h.copy()
            g[np.ix_(hops, back)] *= gamma
            g[np.ix_(back, hops)] *= gamma
            w = np.linalg.norm(g[np.ix_(hops, back)], 2)
            tr = ensemble.matrix_elements(g, d)
            words, H = ensemble.physical_matrix(d, L, tr)
            rw, root, _ = ensemble.rooted_matrix(d, q, L, tr)
            masks = np.array([[a < q for a in x] for x in words])
            counts = masks.sum(axis=1)
            pure = np.linalg.eigvalsh(H[np.ix_(counts == 0, counts == 0)])
            for M in range(1, L+1):
                ix = counts == M
                xm = masks[ix].astype(int)
                pin = xm[:, 0].astype(bool)
                ixr = np.array([sum(a < q for a in x) == M for x in rw])
                basis = [x for i, x in enumerate(rw) if ixr[i]]
                assert len(basis) == comb(L-1, M-1)*q**M*(d-q)**(L-M)
                HM = H[np.ix_(ix, ix)]
                hp = HM[np.ix_(pin, pin)]
                hr = root[np.ix_(ixr, ixr)]
                rebuilt = new_map(basis, M, q, tr)
                defect = max(defect, np.max(abs(rebuilt-hr)), np.max(abs(hr-hr.T.conj())))
                assert np.max(abs(np.linalg.eigvalsh(hr-hp))) <= 2*w+1e-12
                same = np.all(xm[:, None] == xm[None, :], axis=-1)
                moving = HM*(~same)
                assert np.max(abs((xm@xm.T)*HM-(M*HM-moving))) < 1e-12
                assert np.max(abs(np.linalg.eigvalsh(moving))) <= 2*w*min(M, L-M)+1e-12
                e, U = np.linalg.eigh(HM)
                mean = np.real(np.diag(U.T.conj()@moving@U))
                ep, er = map(np.linalg.eigvalsh, [hp, hr])
                mtests += 1
                for beta in [.1, 1.2, 6.]:
                    logz = lambda v: exact.logsumexp(-beta*v)
                    mismatch = logz(e)+np.log(M/L)-logz(ep)
                    loss = -beta*np.dot(np.exp(-beta*e-logz(e)), mean)/M
                    assert -1e-11 <= mismatch <= loss+1e-11
                    assert loss <= 2*beta*w*min(1, (L-M)/M)+1e-11
                    bound = logz(e)+np.log(M/L)-logz(er)
                    assert -2*beta*w-1e-11 <= bound <= 4*beta*w+1e-11
                    rest = logz(e)-logz(pure)-np.log(comb(L, M))-M*np.log(q/(d-q))
                    assert -4*beta*M-1e-11 <= rest <= (4+2*w)*beta*M+1e-11
                    n += 1
    assert defect < 1e-11
    print('fixed-count matrices', mtests, 'thermal tests', n, 'map error', f'{defect:.3g}')


def pressure():
    rng = np.random.default_rng(17184)
    errs = []
    def spectral(A):
        return np.max(np.abs(np.linalg.eigvals(A)))
    for d, q in [(3, 1), (4, 2), (5, 3)]:
        h = rng.uniform(-1, 1, (d, d))
        for beta, mu in product([.3, 1.3, 4.], [-.8, .2, .9]):
            G = np.exp(-beta*h)
            F = G.copy()
            F[:q] *= np.exp(beta*mu)
            s = np.log(spectral(F))/beta
            x = np.exp(-beta*s)
            assert x*spectral(G[q:, q:]) < 1
            K = x*G[:q, :q]+x*x*G[:q, q:]@np.linalg.solve(
                np.eye(d-q)-x*G[q:, q:], G[q:, :q])
            errs.append(abs(np.log(spectral(K))/beta+mu))
    print('all-length interacting classical tests', len(errs), 'inverse error', f'{max(errs):.3g}')
    assert max(errs) < 1e-11


if __name__ == '__main__':
    canonical()
    pressure()
    print('previous cut, renewal tests', exact.thermal_controls()['passed'], len(exact.renewal_controls()))
