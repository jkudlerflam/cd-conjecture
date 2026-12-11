"""DMRG driver for OccModel at fixed residue composition."""
import numpy as np, time, warnings, logging
from tenpy.networks.mps import MPS
from tenpy.algorithms.dmrg import TwoSiteDMRGEngine
from occmodel import OccModel, params
from occblock import BlockModel

def ok(g, m): return g >= 4 if m == 4 else (g >= 3 and g != 4)

def word_of(compo, kind='rr', seed=0):
    m = len(compo); left = list(compo); w = []
    if kind == 'rr':
        while sum(left):
            for a in range(m):
                if left[a]: w.append(a); left[a] -= 1
    else:
        w = [a for a in range(m) for _ in range(compo[a])]
        if kind == 'rand': np.random.default_rng(seed).shuffle(w)
    return w

def place(word, L, m):
    """Positions realising the word, spread roughly uniformly over [0, L)."""
    N = len(word)
    for slack in range(0, 4 * m):
        xs = []; target = (L - 1) / N
        x = None
        for i, a in enumerate(word):
            lo = 0 if x is None else x + 1
            want = int(round(i * target + target / 2)) - slack * 0
            y = max(lo, want - 2 * m)
            while True:
                if y % m == a and (x is None or ok(y - x, m)) and y >= min(want, y): break
                y += 1
            # prefer >= want - m
            while y + m <= want and (x is None or ok(y + m - x, m)): y += m
            xs.append(y); x = y
        if xs[-1] < L: return xs
    # fallback: compact
    xs = []; x = None
    for a in word:
        y = 0 if x is None else x + 1
        while not (y % m == a and (x is None or ok(y - x, m))): y += 1
        xs.append(y); x = y
    assert xs[-1] < L, 'does not fit'
    return xs

def run(q, L, compo, J, Js=None, J2=None, U=5.0, periodic=False, chis=(32, 64, 128), max_sweeps=30,
        word='rr', seed=0, E_tol=1e-9, psi0=None, model=None, verbose=0, mixer=True, block=True, min_sweeps=4):
    m = params(q)['m']
    M = model or (BlockModel if block else OccModel)(q, L, J=J, Js=Js, J2=J2, U=U, periodic=periodic)
    if psi0 is None:
        xs = place(word_of(compo, word, seed), L, m)
        if block:
            bs = M.bs; masks = [0] * (L // bs)
            for x in xs: masks[x // bs] |= 1 << (x % bs)
            st = [f's{s}' for s in masks]
        else:
            st = ['0'] * L
            for x in xs: st[x] = '1'
        psi = MPS.from_product_state(M.lat.mps_sites(), st, bc='finite')
    else:
        psi = psi0
    t0 = time.time(); hist = []
    eng = None
    for k, chi in enumerate(chis):
        opts = dict(trunc_params=dict(chi_max=chi, svd_min=1e-12), max_E_err=E_tol, max_S_err=1e-5, max_trunc_err=1.0,
                    min_sweeps=min_sweeps, max_sweeps=max_sweeps, mixer=mixer if k < len(chis) - 1 else mixer,
                    mixer_params=dict(amplitude=1e-4, decay=1.5, disable_after=8), combine=True)
        eng = TwoSiteDMRGEngine(psi, M, opts)
        E, psi = eng.run()
        te = eng.sweep_stats['max_trunc_err'][-1] if eng.sweep_stats.get('max_trunc_err') else 0.0
        hist.append(dict(chi=chi, E=float(E), maxchi=int(max(psi.chi)), terr=float(te),
                         sweeps=eng.sweeps, sec=round(time.time() - t0, 1)))
        if verbose: print(hist[-1], flush=True)
    S = psi.entanglement_entropy()
    if block:
        n = np.array([psi.expectation_value(f'n{i}') for i in range(M.bs)]).T.reshape(-1)  # site density
    else:
        n = psi.expectation_value('N')
    return dict(q=q, L=L, compo=list(compo), J=J, Js=Js, J2=J2, U=U, periodic=periodic, E=hist[-1]['E'],
                hist=hist, S=[float(s) for s in S], n=[float(v) for v in n]), psi, M
