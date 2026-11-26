#!/usr/bin/env python3
"""Anomalous (number-changing) correlators on a stored right-canonical Z2 MPS (2026-11-25).
  one body:  N1(i,j) = <sm_i sp_j>,               A1(i,j) = <sp_i sp_j>
  pair:      N2(i,j) = <sm_i sm_{i+d} sp_j sp_{j+d}>,  A2(i,j) = <sp_i sp_{i+d} sp_j sp_{j+d}>      (charge 4)
In a phase with emergent particle number A1 and A2 vanish in the bulk; with the charge phase locked by a charge-four term
|A2| -> |N2| at long distance (the charge-two A1 may vanish by the twofold degeneracy, A2 does not).
Reference sites i = L/2 - s - a, s in SS, a = 0..3, so that the pair (i, i + 2s) is centred.
Real arithmetic in the staggered gauge when the state is real (symmetric line); complex arithmetic otherwise (e.g. the
phase-1.53 bond, no gauge).  The gauge phases are restored at the end (frame of the Pauli Hamiltonian).
usage: python anom4.py run.json ckpt.npz out.json | test"""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lib'))
import z2dmrg as Z
SP = Z.SP.real; SM = Z.SM.real; I2 = np.eye(2)
SS = (4, 8, 16, 32, 64)


def opA(A, O):
    return np.einsum('ts,asb->atb', O, A)


def measure(M, gph, ds=(2, 3), refs=None, jmax_c=None):
    L = len(M)
    if refs is None:
        refs = sorted({L // 2 - s - a for s in SS for a in range(4) if L // 2 - s - a >= L // 8})
    jend = L - 1 - max(ds) - max(2, L // 16)
    Eid = np.ones((1, 1)); rows = {}
    out = {'N1': {}, 'A1': {}, 'N2': {}, 'A2': {}, 'one': {}}
    for i in refs:
        for k in ('N1', 'A1'):
            out[k][i] = {}
        for d in ds:
            for k in ('N2', 'A2'):
                out[k][(d, i)] = {}
    for d in ds:
        out['one'][d] = {}

    def prop(E, A, O=None):
        B = A if O is None else opA(A, O)
        Dl, _, Dr = A.shape
        return A.conj().reshape(Dl * 2, Dr).T @ (E @ B.reshape(Dl, 2 * Dr)).reshape(Dl * 2, Dr)

    def Rpair(j, d):
        R = None
        for k in range(j + d, j - 1, -1):
            T = opA(M[k], SP) if k in (j, j + d) else M[k]
            Dl, _, Dr = M[k].shape
            X = T if R is None else (T.reshape(Dl * 2, Dr) @ R.T).reshape(Dl, 2, -1)      # t a b'
            R = M[k].conj().reshape(Dl, -1) @ X.reshape(Dl, -1).T                          # R[a', a] (bra conjugated)
        return R
    for k in range(L):
        A = M[k]; Dl, _, Dr = A.shape
        if k > jend + max(ds):
            break
        Rs = {}
        if k <= jend:
            for d in ds:
                R = Rpair(k, d); Rs[d] = R
                out['one'][d][k] = complex(np.sum(Eid * R))
                for key, E in rows.items():
                    if key[0] in ('N2', 'A2') and key[1] == d and k > key[2] + d:
                        out[key[0]][(d, key[2])][k] = complex(np.sum(E * R))
        if k <= jend:
            spA = opA(A, SP)
            R1 = A.conj().reshape(Dl, -1) @ spA.reshape(Dl, -1).T
            for key, E in rows.items():
                if key[0] in ('N1', 'A1') and k > key[2]:
                    out[key[0]][key[2]][k] = complex(np.sum(E * R1))
        new = {}
        for key, E in rows.items():
            O = None
            if key[0] in ('N2', 'A2') and k == key[2] + key[1]:
                O = SM if key[0] == 'N2' else SP
            new[key] = prop(E, A, O)
        if k in refs:
            new[('N1', 0, k)] = prop(Eid, A, SM); new[('A1', 0, k)] = prop(Eid, A, SP)
            for d in ds:
                new[('N2', d, k)] = prop(Eid, A, SM); new[('A2', d, k)] = prop(Eid, A, SP)
        rows = new
        Eid = prop(Eid, A)
    g = gph
    res = dict(L=L, refs=refs, ds=list(ds), norm=None)
    cj = np.conj
    for i in refs:
        for nm, f in (('N1', lambda i, j: cj(g[i]) * g[j]), ('A1', lambda i, j: g[i] * g[j])):
            res.setdefault(nm, {})[str(i)] = [[j, (v * f(i, j)).real, (v * f(i, j)).imag] for j, v in sorted(out[nm][i].items())]
        for d in ds:
            for nm, f in (('N2', lambda i, j: cj(g[i]) * cj(g[i + d]) * g[j] * g[j + d]), ('A2', lambda i, j: g[i] * g[i + d] * g[j] * g[j + d])):
                res.setdefault(nm, {})['%d_%d' % (d, i)] = [[j, (v * f(i, j)).real, (v * f(i, j)).imag] for j, v in sorted(out[nm][(d, i)].items())]
    res['one'] = {str(d): [[j, (v * g[j] * g[j + d]).real, (v * g[j] * g[j + d]).imag] for j, v in sorted(out['one'][d].items())] for d in ds}
    return res


def main():
    fj, fc, fo = sys.argv[1:4]
    d = json.load(open(fj)); z = np.load(fc); L = len([k for k in z.files if k.startswith('M')])
    M = [z['M%d' % j] for j in range(L)]
    g = Z.gauge_phases(L, d['cfg'].get('gauge')) if d['cfg']['model'] not in ('xx1', 'xx2') else np.ones(L, complex)
    t0 = time.time(); r = measure(M, g); r['t'] = time.time() - t0; r['cfg'] = d['cfg']; r['chi'] = max(m.shape[2] for m in M)
    json.dump(r, open(fo, 'w')); print('wrote', fo, 't=%.0fs' % r['t'], flush=True)


def test(dt=float):
    """dense check at L = 12 on a random parity-symmetric MPS (real or complex)"""
    L = 12; psi = Z.random_mps(L, 0, D0=12, seed=5, dtype=dt); M = psi.M
    g = Z.gauge_phases(L, 'stag')
    v = np.ones((1, 1))
    for A in M:
        v = np.tensordot(v, A, ([v.ndim - 1], [0]))
    v = v.reshape(-1)

    def ev(ops):
        w = v.reshape([2] * L).astype(complex)
        for k, O in ops.items():
            w = np.moveaxis(np.tensordot(O, w, ([1], [k])), 0, k)
        return np.vdot(v, w.reshape(-1))
    refs = [2, 3, 4]
    r = measure(M, g, ds=(2, 3), refs=refs)
    err = 0
    for i in refs:
        for nm, O1 in (('N1', 'm'), ('A1', 'p')):
            for j, a, b in r[nm][str(i)]:
                ops = {i: (np.conj(g[i]) * SM if O1 == 'm' else g[i] * SP), j: g[j] * SP}
                err = max(err, abs(ev(ops) - (a + 1j * b)))
        for d in (2, 3):
            for nm in ('N2', 'A2'):
                for j, a, b in r[nm]['%d_%d' % (d, i)]:
                    f = (lambda k: np.conj(g[k]) * SM) if nm == 'N2' else (lambda k: g[k] * SP)
                    err = max(err, abs(ev({i: f(i), i + d: f(i + d), j: g[j] * SP, j + d: g[j + d] * SP}) - (a + 1j * b)))
    for d in (2, 3):
        for j, a, b in r['one'][str(d)]:
            err = max(err, abs(ev({j: g[j] * SP, j + d: g[j + d] * SP}) - (a + 1j * b)))
    print('anom4 test (%s): max |MPS - dense| = %.1e' % (dt.__name__, err))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'test':
        test(float); test(complex)
    else:
        main()
