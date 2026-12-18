"""Check the saved two-flavour minima by dense solutions of every charge block."""
from pathlib import Path
import sys
import json
import numpy as np
from scipy.linalg import eigh

source = Path(__file__).resolve().parent.parent / "routeA_demonstrator_n2"
sys.path.insert(0, str(source))
import cell2 as C
import effective2
from selector2 import run_operator


def spectrum(k, lam, par, half=None):
    """Lowest pair in every charge block, with idle interior y's removed."""
    H = run_operator(k, lam, par, with_left=half != 'L', with_right=half != 'R')
    dims = (4,) + (9,)*k + (4,)
    labels = np.indices(dims).reshape(k+2, -1).T
    # y is a spectator unless its site has an endpoint check.
    keep = (labels[:, 2:k] % 3 == 0).all(axis=1)
    if half == 'R':
        keep &= (labels[:, k] % 3 == 0) & (labels[:, -1] == 0)
    if half == 'L':
        keep &= (labels[:, 1] % 3 == 0) & (labels[:, 0] == 0)
    indices = np.flatnonzero(keep)
    rows = H[indices, :]
    assert np.linalg.norm(rows[:, ~keep].data) < 1e-12
    A = rows[:, indices].tocoo()
    charge = C.charges()[labels[keep] + np.array([9]+[0]*k+[9])].sum(axis=1)
    sectors, inverse = np.unique(charge, axis=0, return_inverse=True)
    inverse = inverse.ravel()
    assert np.linalg.norm(A.data[inverse[A.row] != inverse[A.col]]) < 1e-12
    A = A.tocsr()
    best = float("inf")
    for i in range(len(sectors)):
        ind = np.flatnonzero(inverse == i)
        block = A[ind, :][:, ind].toarray()
        val, vec = eigh(block, subset_by_index=[0, 0])
        if val[0] < best:
            best = float(val[0])
            v = np.zeros(H.shape[0], complex)
            v[indices[ind]] = vec[:, 0]
    residual = float(np.linalg.norm(H @ v - best*v))
    assert residual < 1e-10 and abs(np.linalg.norm(v)-1) < 1e-10
    # Test a trial state built without the diagonalizer. The Bell ends
    # decouple from B. At lam=0 this gives an exact zero eigenvector.
    check = dict(blocks=len(sectors), residual=residual)
    if k >= 2:
        parts = [np.eye(4)[0], np.eye(9)[0] if half == 'L' else C.bell('R')]
        parts += [np.eye(9)[0]]*(k-2)
        parts += [np.eye(9)[0] if half == 'R' else C.bell('L'), np.eye(4)[0]]
        trial = parts[0]
        for x in parts[1:]:
            trial = np.kron(trial, x)
        trial_E = float(np.vdot(trial, H @ trial).real)
        check['trial_energy'] = trial_E
        assert best <= trial_E + 1e-10
        if lam == 0:
            assert np.linalg.norm(H @ trial) < 1e-12 and abs(best) < 1e-10
            best = 0.0
    return best, check


def tail_infimum(mu, f, vmin, lam, start):
    """Affine in 1/(k+1). Include its endpoint at infinite length."""
    return min((-mu + sum(f.values()) + vmin*lam*(start-3))/(start+1), vmin*lam)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    data = json.loads((source / 'data' / 'selector2.json').read_text())
    par = dict(effective2.DEFAULT)
    assert data['par'] == json.loads(json.dumps(par))
    for key, row in data['res'].items():
        lam = float(key)
        minima, endpoints, checks = {}, {}, {}
        for k in range(1, data['args']['kmax']+1):
            minima[k], checks[k] = spectrum(k, lam, par)
            assert abs(minima[k] - row['e'][str(k)]) < 1e-10
        for side, label in [('R', 'f'), ('L', 'f_left')]:
            endpoints[side], checks[side] = spectrum(2, lam, par, half=side)
            assert abs(endpoints[side] - row[label]) < 1e-10
        tail = tail_infimum(data['args']['mu'], endpoints, -2, lam, max(minima)+1)
        assert abs(tail-row['u']['tail']) < 1e-10
        print(f"lambda={key}  minima={minima}  endpoints={endpoints}  tail={tail}")
        print('blocks', sum(c['blocks'] for c in checks.values()),
              'max residual', max(c['residual'] for c in checks.values()), flush=True)
