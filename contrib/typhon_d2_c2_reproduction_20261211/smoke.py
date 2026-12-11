"""Smoke test for z2mps.py (Claude Opus 5.5 subagent, 2026-12-11).

1. Exact diagonalization (own bit-basis code, independent of the MPO) against DMRG at L = 10 and 12,
   three models, both parity sectors: energies and the full entanglement profile.
2. DMRG against recorded repository values:
   p153c, L = 64, both sectors, chi <= 384   (C190g outG: E = -650.0414853399 even, -650.0414362973 odd,
                                              Sbar6 = 1.6090 / 1.5885)
   four-term chain delta = 3/16, h = 1.783, L = 32 and 64 even (TeNPy table: E/L = -1.0600995322, -1.0490937648)
3. Timing of one effective-Hamiltonian application and one split at chi = 512, 1024, 1536 (synthetic blocks).
Writes ../results/smoke.json.
"""
import json
import os
import sys
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import z2mps as Z  # noqa: E402
import run as R  # noqa: E402

OUT = sys.argv[1] if len(sys.argv) > 1 else '../results'
os.makedirs(OUT, exist_ok=True)
res = {}


def log(*a):
    print(time.strftime('%H:%M:%S'), *a, flush=True)


# ---------------------------------------------------------------- 1. ED
def ed(J, h, L, P):
    states = np.array([k for k in range(2 ** L) if bin(k).count('1') % 2 == P], dtype=np.int64)
    idx = -np.ones(2 ** L, dtype=np.int64)
    idx[states] = np.arange(len(states))
    rows, cols, vals = [], [], []
    bits = lambda k, j: (k >> j) & 1

    def act(a, t):
        # returns (flip, amplitude) of sigma^a on bit value array t
        if a == 'X':
            return 1, np.ones(t.shape, dtype=complex)
        if a == 'Y':
            return 1, np.where(t == 0, 1j, -1j)
        return 0, (1 - 2 * t).astype(complex)

    diag = np.zeros(len(states), dtype=complex)
    for j in range(L):
        diag += h.get('Z', 0.0) * (1 - 2 * bits(states, j))
    for j in range(L - 1):
        for ab, c in J.items():
            if c == 0:
                continue
            a, b = ab
            tb = bits(states, j + 1)
            fb, ampb = act(b, tb)
            k1 = states ^ (fb << (j + 1))
            ta = bits(k1, j)
            fa, ampa = act(a, ta)
            k2 = k1 ^ (fa << j)
            amp = c * ampa * ampb
            if fa == 0 and fb == 0:
                diag += amp
            else:
                rows.append(idx[k2]); cols.append(np.arange(len(states))); vals.append(amp)
    H = sp.coo_matrix((np.concatenate(vals) if vals else np.zeros(0),
                       (np.concatenate(rows) if rows else np.zeros(0, int), np.concatenate(cols) if cols else np.zeros(0, int))),
                      shape=(len(states), len(states))).tocsr() + sp.diags(diag)
    assert abs(H - H.conj().T).max() < 1e-12
    Hd = H.toarray()
    w, v = np.linalg.eigh(Hd)
    psi = np.zeros(2 ** L, dtype=complex)
    psi[states] = v[:, 0]
    # entanglement profile; bit j = site j, reshape with site 0 as the most significant axis
    S = []
    T = psi.reshape([2] * L[::-1] if False else [2] * L)  # axes ordered bit L-1 ... bit 0
    T = np.transpose(T, list(range(L))[::-1])               # axes ordered site 0 ... site L-1
    for l in range(1, L):
        M = T.reshape(2 ** l, -1)
        s = np.linalg.svd(M, compute_uv=False) ** 2
        s = s[s > 1e-300]
        S.append(float(-np.sum(s * np.log(s))))
    return w[0], w[1], S


models = {'p153c': {'name': 'p153c'}, 'sym40_n316': {'name': 'sym40_n316'},
          'fourterm': {'name': 'fourterm', 'delta': 3 / 16, 'hfield': 1.783}}
res['ed'] = []
ok_all = True
for L in (10, 12):
    for mn, spec in models.items():
        mpo, J, h, shift = Z.model(spec)
        for P in (0, 1):
            E0, E1, Sed = ed(J, h, L, P)
            run = {'tag': 'ed', 'L': L, 'P': P, 'init': 'rand:7:8'}
            mps = R.init_state(run, np.random.default_rng(7))
            dm = Z.DMRG(mps, mpo)
            for chi, tol in ((16, 1e-10), (64, 1e-12), (128, 1e-12), (128, 1e-12), (128, 1e-12)):
                r = dm.sweep(chi, tol, 0.0, np.random.default_rng(1))
            Ed = r['E'] - L * shift
            dm.mps.schmidt_form()
            Sd = dm.mps.entropies()
            Echk = Z.expectation_mpo(dm.mps, mpo).real - L * shift
            dS = float(np.max(np.abs(np.array(Sd) - np.array(Sed))))
            ok = abs(Ed - E0) < 1e-9 and dS < 1e-6 and abs(Echk - E0) < 1e-9
            ok_all &= ok
            res['ed'].append(dict(model=mn, L=L, P=P, E_ed=E0, E_dmrg=Ed, E_check=Echk, dE=Ed - E0, gap_ed=E1 - E0,
                                  maxdS=dS, ok=bool(ok)))
            log('ED %-10s L=%d P=%d  E_ed=%.12f  E_dmrg=%.12f  dE=%.1e  maxdS=%.1e  %s' % (
                mn, L, P, E0, Ed, Ed - E0, dS, 'OK' if ok else 'FAIL'))
res['ed_ok'] = bool(ok_all)

# ---------------------------------------------------------------- 1b. variance check at L = 10 (ED state is exact, so var ~ 0)
mpo, J, h, shift = Z.model(models['p153c'])
mps = R.init_state({'L': 10, 'P': 0, 'init': 'rand:3:8'}, np.random.default_rng(3))
dm = Z.DMRG(mps, mpo)
for chi in (8, 8):
    r = dm.sweep(chi, 1e-10, 0.0, np.random.default_rng(1))
m = R.measure_state(dm.mps, mpo, shift, 10, r['E'], True, True)
# direct variance from ED-free check: build dense H from MPO contraction is not available; compare the
# truncated (chi = 8) state's variance with <H^2> - <H>^2 from an explicit dense vector
psi = np.zeros(1, dtype=complex)
# dense vector of the MPS
vec = {0: np.ones((1, 1), dtype=complex)}
for i in range(10):
    new = {}
    for (p, s), A in dm.mps.A.__getitem__(i).items():
        if p not in vec:
            continue
        blk = np.einsum('xa,ab->xb', vec[p], A)          # (prefix states, D)
        # prefix index: append site bit s as least significant of the site-0-major ordering
        base = np.zeros((vec[p].shape[0] * 2, A.shape[1]), dtype=complex)
        base[s::2] = blk
        pk = p ^ s
        new[pk] = new[pk] + base if pk in new else base
    vec = new
psi = vec[0][:, 0]
# dense H in site-0-major order
_, J_, h_, _ = Z.model(models['p153c'])


def dense_H(J, h, L):
    ops = {'X': Z.PX, 'Y': Z.PY, 'Z': Z.PZ}
    H = np.zeros((2 ** L, 2 ** L), dtype=complex)
    for j in range(L):
        H += h['Z'] * np.kron(np.kron(np.eye(2 ** j), Z.PZ), np.eye(2 ** (L - j - 1)))
    for j in range(L - 1):
        for ab, c in J.items():
            H += c * np.kron(np.kron(np.kron(np.eye(2 ** j), ops[ab[0]]), ops[ab[1]]), np.eye(2 ** (L - j - 2)))
    return H


Hd = dense_H(J_, h_, 10)
eH = np.vdot(psi, Hd @ psi).real
var_dense = np.vdot(Hd @ psi, Hd @ psi).real - eH ** 2
res['variance_check'] = dict(var_mpo=m['variance'], var_dense=float(var_dense), E_dense=float(eH),
                             E_check=m['E_check_phys'], norm=float(np.vdot(psi, psi).real))
log('variance check chi=8 L=10: mpo %.6e dense %.6e   E %.12f vs %.12f' % (m['variance'], var_dense, m['E_check_phys'], eH))
# one-point / correlator check against the dense vector
b, bd, n = Z.BOP, Z.BDOP, Z.NOP


def dense_op(ops, L):
    M = np.eye(1)
    for j in range(L):
        M = np.kron(M, ops.get(j, np.eye(2)))
    return M


chk = []
for ops in ({3: bd, 7: b}, {2: b, 4: b}, {1: b, 3: b, 6: b, 8: b}, {2: bd, 4: bd, 6: b, 8: b}, {5: n, 2: n}):
    a1 = Z.expect_string(dm.mps, ops)
    a2 = np.vdot(psi, dense_op(ops, 10) @ psi)
    chk.append(abs(a1 - a2))
g = Z.scan(dm.mps, {2: bd, 4: bd}, {0: b, 2: b}, [5, 6, 7])
g2 = [np.vdot(psi, dense_op({2: bd, 4: bd, j: b, j + 2: b}, 10) @ psi) for j in (5, 6, 7)]
chk.append(float(np.max(np.abs(np.array(g) - np.array(g2)))))
res['corr_check_maxerr'] = float(max(chk))
log('correlator check max error %.2e' % max(chk))

# ---------------------------------------------------------------- 2. recorded values
ref = {'p153c_L64_P0': (-650.0414853399, 1.6090), 'p153c_L64_P1': (-650.0414362973, 1.5885),
       'four_L32_P0': (-1.0600995322 * 32, None), 'four_L64_P0': (-1.0490937648 * 64, None)}
lad = [[32, 2, 2, 1e-7, 1e-4], [64, 2, 2, 1e-8, 1e-5], [128, 2, 2, 1e-8, 0.0], [256, 2, 4, 1e-9, 0.0],
       [384, 2, 6, 1e-9, 0.0]]
runs = [dict(tag='smoke_p153c_L64_P0', model=models['p153c'], L=64, P=0, init='rand:11:16', seed=11, ladder=lad),
        dict(tag='smoke_p153c_L64_P1', model=models['p153c'], L=64, P=1, init='rand:12:16', seed=12, ladder=lad),
        dict(tag='smoke_p153c_L64_P0_prod', model=models['p153c'], L=64, P=0, init='prod:14', seed=13, ladder=lad),
        dict(tag='smoke_four_L32_P0', model=models['fourterm'], L=32, P=0, init='rand:14:16', seed=14, ladder=lad[:4]),
        dict(tag='smoke_four_L64_P0', model=models['fourterm'], L=64, P=0, init='rand:15:16', seed=15, ladder=lad)]
res['recorded'] = []
ck = os.path.join(OUT, 'smoke_ckpt')
for run in runs:
    for r_ in run['ladder']:
        pass
    run['measure'] = run['tag'].endswith('P0') and 'p153c' in run['tag']
    rec = R.run_one(run, OUT, ck, log=log)
    st = rec['stages'][-1]
    key = {'smoke_p153c_L64_P0': 'p153c_L64_P0', 'smoke_p153c_L64_P1': 'p153c_L64_P1',
           'smoke_p153c_L64_P0_prod': 'p153c_L64_P0', 'smoke_four_L32_P0': 'four_L32_P0',
           'smoke_four_L64_P0': 'four_L64_P0'}[run['tag']]
    Eref, Sref = ref[key]
    d = dict(tag=run['tag'], E=st['E_phys'], E_ref=Eref, dE=st['E_phys'] - Eref, Sbar6=st['Sbar6'], Sbar6_ref=Sref,
             variance=st.get('variance'), trunc=st['trunc'], chi=st['chi'], t_wall=rec.get('t_wall'))
    res['recorded'].append(d)
    log('REF %s  E=%.10f  ref=%.10f  dE=%.2e  S6=%.4f (ref %s)  var=%s' % (
        run['tag'], d['E'], Eref, d['dE'], d['Sbar6'], Sref, d['variance']))
import shutil
shutil.rmtree(ck, ignore_errors=True)

# ---------------------------------------------------------------- 3. timing
mpo, J, h, shift = Z.model(models['p153c'])
res['timing'] = []
for chi in (512, 1024, 1536):
    rng = np.random.default_rng(0)
    L = 8
    mps = Z.MPS(L, 0)
    for i in range(L + 1):
        mps.D[i] = [chi // 2, chi // 2]
    mps.D[0] = [1, 0]
    mps.D[L] = [1, 0]
    dm = Z.DMRG.__new__(Z.DMRG)
    dm.mps, dm.mpo = mps, mpo
    hd = chi // 2
    Lenv = {a: {p: (rng.standard_normal((hd, hd)) + 0j) for p in (0, 1)} for a in range(5)}
    Lenv[0] = {0: 'I', 1: 'I'}
    Renv = {a: {p: (rng.standard_normal((hd, hd)) + 0j) for p in (0, 1)} for a in range(5)}
    Renv[4] = {0: 'I', 1: 'I'}
    th = {(pl, s1, s2): rng.standard_normal((hd, hd)) + 1j * rng.standard_normal((hd, hd))
          for pl in (0, 1) for s1 in (0, 1) for s2 in (0, 1)}
    dm._matvec_blocks(th, Lenv, Renv)
    t0 = time.time()
    for _ in range(3):
        dm._matvec_blocks(th, Lenv, Renv)
    tmv = (time.time() - t0) / 3
    M = rng.standard_normal((chi, chi)) + 1j * rng.standard_normal((chi, chi))
    t0 = time.time()
    Z._svd(M)
    tsvd = 2 * (time.time() - t0)
    res['timing'].append(dict(chi=chi, t_matvec=tmv, t_split=tsvd))
    log('timing chi=%d  matvec %.3f s   split (two sectors) %.3f s' % (chi, tmv, tsvd))

with open(os.path.join(OUT, 'smoke.json'), 'w') as f:
    json.dump(res, f, indent=1)
log('done')
