"""Driver for the independent d = 2, c ~ 2 reproduction (Claude Opus 5.5 subagent, 2026-12-11).

usage:  python run.py --plan plans/<name>.json [--out ../results] [--ckpt-root DIR]

A plan is {"runs": [run, ...]}; each run is
  {"tag": str, "model": {...}, "L": int, "P": 0|1, "init": "rand:<seed>:<chi0>" | "prod:<N>",
   "ladder": [[chi, min_sweeps, max_sweeps, lanczos_tol, noise], ...],
   "stop": [dE, dS6]            (stage stop rule between consecutive sweeps, default [1e-9, 2e-4]),
   "var_chi": int               (energy variance measured at stages with chi >= var_chi, default 256),
   "measure": bool              (correlators on the final state, default true)}
Runs are executed in order.  Each run checkpoints its MPS after every sweep under <ckpt-root>/<tag>/ and
resumes from there if the job is resubmitted.  Output: <out>/<tag>.json (rewritten after every sweep).
"""
import argparse
import json
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import z2mps as Z  # noqa: E402


def sbar(S, L, W):
    """mean of S(l) over cuts l with |l - L/2| <= W; S[l-1] is the cut with l sites on the left."""
    ls = [l for l in range(1, L) if abs(l - L // 2) <= W]
    return float(np.mean([S[l - 1] for l in ls]))


def c_profile(S, L, lo, hi):
    ls = np.array([l for l in range(1, L) if lo * L <= l <= hi * L])
    x = np.log(2 * L / np.pi * np.sin(np.pi * ls / L)) / 6
    y = np.array([S[l - 1] for l in ls])
    A = np.vstack([x, np.ones_like(x)]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    # smoothed version: average neighbouring cuts to suppress the 2-site / Friedel oscillation
    ys = np.convolve(np.array(S), np.ones(4) / 4, mode='same')
    ys = np.array([ys[l - 1] for l in ls])
    coef2, *_ = np.linalg.lstsq(A, ys, rcond=None)
    return float(coef[0]), float(coef2[0])


def init_state(run, rng):
    L, P = run['L'], run['P']
    kind = run['init'].split(':')
    if kind[0] == 'rand':
        chi0 = int(kind[2]) if len(kind) > 2 else 16
        return Z.MPS.random(L, P, chi0, rng)
    if kind[0] == 'prod':
        N = int(kind[1])
        if N % 2 != P:
            raise ValueError('prod:N must have parity P')
        occ = [0] * L
        pos = np.round((np.arange(N) + 0.5) * L / N - 0.5).astype(int)
        for p in pos:
            occ[p] = 1
        return Z.MPS.product(occ, P)
    raise ValueError(run['init'])


def measure_state(mps, mpo, shift, L, E_mpo, do_var, do_corr):
    """mps is put into Schmidt form (state unchanged).  Returns dict of observables."""
    t0 = time.time()
    mps.schmidt_form()
    S = mps.entropies()
    out = {'S': S, 'D': [list(d) for d in mps.D]}
    for W in (1, 6, 12):
        out['Sbar%d' % W] = sbar(S, L, W)
    out['SbarQ'] = sbar(S, L, L // 8)           # central quarter
    out['c_prof_half'], out['c_prof_half_smooth'] = c_profile(S, L, 0.25, 0.75)
    out['c_prof_wide'], out['c_prof_wide_smooth'] = c_profile(S, L, 0.125, 0.875)
    zs = [Z.expect_string(mps, {i: Z.PZ}).real for i in range(L)]
    n = [(1 - z) / 2 for z in zs]
    out['n'] = n
    out['N_tot'] = float(sum(n))
    out['n_mid'] = float(np.mean(n[L // 4: 3 * L // 4]))
    # energy check with a full contraction
    E_chk = Z.expectation_mpo(mps, mpo).real
    out['E_check_phys'] = E_chk - L * shift
    if do_var:
        t1 = time.time()
        m2 = mpo.shifted(-E_chk / L)
        h1 = Z.expectation_mpo(mps, m2).real
        h2 = Z.expectation_mpo(mps, Z.ProductMPO(m2, m2)).real
        out['variance'] = h2 - h1 ** 2
        out['variance_per_site'] = out['variance'] / L
        out['t_var'] = time.time() - t1
    if do_corr:
        out['corr'] = correlators(mps, L)
    out['t_meas'] = time.time() - t0
    return out


def _c(z):
    return [float(np.real(v)) for v in z], [float(np.imag(v)) for v in z]


def correlators(mps, L):
    """Two-point functions from a fixed reference i0 = L/4 (j up to L - 4) and one-point pair fields."""
    b, bd, nn = Z.BOP, Z.BDOP, Z.NOP
    res = {}
    for i0 in (L // 4, L // 8):
        js = list(range(i0 + 4, L - 4))
        d = {'i0': i0, 'j': js}
        ni = Z.expect_string(mps, {i0: nn}).real
        nj = [Z.expect_string(mps, {j: nn}).real for j in js]
        g = Z.scan(mps, {i0: nn}, {0: nn}, js)
        d['nn_conn'] = [float(np.real(x)) - ni * y for x, y in zip(g, nj)]
        d['G1_re'], d['G1_im'] = _c(Z.scan(mps, {i0: bd}, {0: b}, js))
        for sep in (2, 3):
            # normal pair correlator <P^dag_i0 P_j>,   P_i = b_i b_{i+sep}
            g = Z.scan(mps, {i0: bd, i0 + sep: bd}, {0: b, sep: b}, [j for j in js if j > i0 + sep])
            d['pair%d_re' % sep], d['pair%d_im' % sep] = _c(g)
            # anomalous charge-four correlator <P_i0 P_j>
            g = Z.scan(mps, {i0: b, i0 + sep: b}, {0: b, sep: b}, [j for j in js if j > i0 + sep])
            d['quart%d_re' % sep], d['quart%d_im' % sep] = _c(g)
            # anomalous charge-two correlator <b_i0 b_j> ... sep is a dummy here; computed once below
        d['anom2_re'], d['anom2_im'] = _c(Z.scan(mps, {i0: b}, {0: b}, js))
        res['ref%d' % i0] = d
    # one-point pair fields <b_i b_{i+d}> across the chain
    for sep in (1, 2, 3):
        v = [Z.expect_string(mps, {i: b, i + sep: b}) for i in range(L - sep)]
        res['P1pt_sep%d_re' % sep], res['P1pt_sep%d_im' % sep] = _c(v)
    return res


def write_json(fn, rec):
    tmp = fn + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(rec, f)
    os.replace(tmp, fn)


def run_one(run, outdir, ckpt_root, log=print):
    tag = run['tag']
    L, P = run['L'], run['P']
    mpo, J, h, shift = Z.model(run['model'])
    ladder = run['ladder']
    dE_stop, dS_stop = run.get('stop', [1e-9, 2e-4])
    var_chi = run.get('var_chi', 256)
    os.makedirs(outdir, exist_ok=True)
    outfn = os.path.join(outdir, tag + '.json')
    ck = os.path.join(ckpt_root, tag)
    os.makedirs(ck, exist_ok=True)
    ckmps, ckrec = os.path.join(ck, 'mps.npz'), os.path.join(ck, 'record.json')
    seed = run.get('seed', 0)
    rng = np.random.default_rng(seed)
    if os.path.exists(ckrec) and os.path.exists(ckmps):
        rec = json.load(open(ckrec))
        if rec.get('status') == 'done':
            log('[%s] already done' % tag)
            write_json(outfn, rec)
            return rec
        mps, _ = Z.MPS.load(ckmps)
        log('[%s] resuming at stage %d sweep %d' % (tag, rec['pos'][0], rec['pos'][1]))
    else:
        rec = {'tag': tag, 'run': run, 'J': J, 'h': h, 'shift': shift, 'hist': [], 'stages': [],
               'pos': [0, 0], 'status': 'running', 'code': 'z2mps.py (independent numpy Z2 two-site DMRG)'}
        mps = init_state(run, rng)
    dm = Z.DMRG(mps, mpo)
    t_start = time.time()
    while rec['pos'][0] < len(ladder):
        si, sw = rec['pos']
        chi, smin, smax, tol, noise = ladder[si]
        r = dm.sweep(chi, tol, noise, rng)
        r['E_phys'] = r['E'] - L * shift
        r.update(stage=si, chi=chi, sweep=sw, noise=noise, tol=tol)
        for W in (1, 6, 12):
            r['Sbar%d' % W] = sbar(r['S'], L, W)
        Ssw = r.pop('S')
        rec['hist'].append(r)
        log('[%s] chi=%d sw=%d E=%.12f trunc=%.2e res=%.1e nmv=%d Dmax=%d S6=%.5f t=%.0fs' % (
            tag, chi, sw, r['E_phys'], r['trunc'], r['res'], r['nmv'], r['Dmax'], r['Sbar6'], r['t']))
        sw += 1
        done_stage = sw >= smax
        if sw >= smin and len(rec['hist']) >= 2 and rec['hist'][-2]['chi'] == chi and noise == 0:
            a, b = rec['hist'][-2], rec['hist'][-1]
            if abs(a['E_phys'] - b['E_phys']) < dE_stop and abs(a['Sbar6'] - b['Sbar6']) < dS_stop:
                done_stage = True
        if done_stage:
            meas = measure_state(dm.mps, mpo, shift, L, r['E'], chi >= var_chi,
                                 run.get('measure', True) and si == len(ladder) - 1)
            meas.update(chi=chi, E_phys=r['E_phys'], trunc=r['trunc'], res=r['res'], sweeps=sw,
                        S_sweep=Ssw, last_dE=(rec['hist'][-2]['E_phys'] - r['E_phys']) if len(rec['hist']) > 1 else None)
            rec['stages'].append(meas)
            log('[%s] stage chi=%d done: E=%.12f Echk=%.12f S1=%.5f S6=%.5f S12=%.5f cprof=%.3f n_mid=%.4f N=%.3f var=%s tmeas=%.0fs' % (
                tag, chi, r['E_phys'], meas['E_check_phys'], meas['Sbar1'], meas['Sbar6'], meas['Sbar12'],
                meas['c_prof_half'], meas['n_mid'], meas['N_tot'], meas.get('variance'), meas['t_meas']))
            dm.rebuild_right()       # state is now in exact right-canonical form
            rec['pos'] = [si + 1, 0]
        else:
            rec['pos'] = [si, sw]
        rec['t_wall'] = rec.get('t_wall', 0) + (time.time() - t_start)
        t_start = time.time()
        if rec['pos'][0] >= len(ladder):
            rec['status'] = 'done'
        dm.mps.save(ckmps)
        write_json(ckrec, rec)
        write_json(outfn, rec)
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--plan', required=True)
    ap.add_argument('--out', default='../results')
    ap.add_argument('--ckpt-root', default=os.path.expanduser('~/cd-conjecture/ckpt/d2c2_20261211'))
    ap.add_argument('--only', default=None, help='comma-separated tags')
    a = ap.parse_args()
    plan = json.load(open(a.plan))
    os.makedirs(a.out, exist_ok=True)
    try:
        import threadpoolctl
        print('threadpool:', json.dumps(threadpoolctl.threadpool_info())[:600], flush=True)
    except Exception:
        pass
    only = set(a.only.split(',')) if a.only else None
    for run in plan['runs']:
        if only and run['tag'] not in only:
            continue
        run_one(run, a.out, a.ckpt_root, log=lambda s: print(time.strftime('%H:%M:%S'), s, flush=True))


if __name__ == '__main__':
    main()
