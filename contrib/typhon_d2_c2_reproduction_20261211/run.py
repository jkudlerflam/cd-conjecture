"""Driver for the independent d = 2, c ~ 2 reproduction (Claude Opus 5.5 subagent, 2026-12-11).

usage:  python run.py --plan plans/<name>.json [--out ../results] [--ckpt-root DIR]

A plan is {"runs": [run, ...]}; each run is
  {"tag": str, "model": {...}, "L": int, "P": 0|1, "init": "rand:<seed>:<chi0>" | "prod:<N>",
   "ladder": [[chi, min_sweeps, max_sweeps, lanczos_tol, noise], ...],
   "stop": [dE, dS6]            (stage stop rule between consecutive sweeps, default [1e-9, 2e-4]),
   "var_chi": int               (energy variance measured at stages with chi >= var_chi, default 256),
   "measure": bool              (correlators on the final state, default true)}
Runs are executed in order.  Each run checkpoints under <ckpt-root>/<tag>/mps.npz after every sweep, before and
after every stage measurement, and inside a sweep every --ckpt-interval seconds (default 1 h); under Slurm it also
writes a last checkpoint --stop-margin seconds (default 30 min) before the job's end and exits with status 75.
A resubmitted job resumes from there, mid-sweep if need be, and continues exactly as an uninterrupted run would
(MPS, sweep position and direction, partial sweep statistics and the rng state are saved; environments are rebuilt).
Checkpoints of the 2026-12-11 code (end-of-sweep only, mps.npz + record.json) still load.
Output: <out>/<tag>.json (rewritten after every sweep).
"""
import argparse
import json
import os
import signal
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


CKPT_FORMAT = 2


def load_checkpoint(ck, load_mps=True):
    """Read a checkpoint directory without modifying it.  Returns (mps or None, rec, mid, rng_state, fmt) or None.

    Format 2 (this code): mps.npz alone is authoritative; its 'extra' field is a JSON string
      {"format": 2, "rec": <record>, "mid": null | {"stage", "sweep", "state": <sweep progress>}, "rng": <state>}
    written atomically (tmp + os.replace) together with the tensors.  record.json is a mirror for reading.
    Format 1 (end-of-sweep checkpoints of the 2026-12-11 code, e.g. the L = 256 -r3 runs): mps.npz without
    'extra' plus record.json; resumes at the start of sweep rec['pos'] with a freshly seeded rng, as before."""
    ckmps, ckrec = os.path.join(ck, 'mps.npz'), os.path.join(ck, 'record.json')
    if not os.path.exists(ckmps):
        return None
    if load_mps:
        mps, extra = Z.MPS.load(ckmps)
    else:
        mps = None
        with np.load(ckmps, allow_pickle=False) as z:
            extra = str(z['extra']) if 'extra' in z.files else None
    meta = json.loads(extra) if extra and extra.startswith('{') else None
    if meta is not None and meta.get('format') == CKPT_FORMAT:
        return mps, meta['rec'], meta.get('mid'), meta.get('rng'), CKPT_FORMAT
    if not os.path.exists(ckrec):
        return None
    with open(ckrec) as f:
        rec = json.load(f)
    return mps, rec, None, None, 1


def _check_ladder(rec, run, log):
    """A resumed run may change the plan only ahead of its position: finished stages must be identical, the current
    stage (if begun) keeps chi, tol and noise; its sweep limits and later stages may change."""
    old, new = rec['run']['ladder'], run['ladder']
    si, sw = rec['pos']
    begun = sw > 0 or rec.get('mid_begun', False)
    for k in range(min(si, len(old))):
        if k >= len(new) or [float(x) for x in old[k]] != [float(x) for x in new[k]]:
            raise ValueError('plan changes finished stage %d: %s -> %s' % (k, old[k], new[k] if k < len(new) else None))
    if begun and si < len(old):
        if si >= len(new) or [old[si][0], old[si][3], old[si][4]] != [new[si][0], new[si][3], new[si][4]]:
            raise ValueError('plan changes chi/tol/noise of the running stage %d' % si)
    if old != new or {k: v for k, v in rec['run'].items() if k != 'ladder'} != {k: v for k, v in run.items() if k != 'ladder'}:
        rec.setdefault('plan_history', []).append({'pos': list(rec['pos']), 'hist_len': len(rec['hist']), 'run': rec['run']})
        rec['run'] = run
        log('[%s] plan changed at stage %d sweep %d; ladder now %s' % (run['tag'], si, sw, [l[0] for l in new]))


class Checkpointer:
    """Writes the checkpoint (format 2): after every sweep, before and after every stage measurement, and inside a
    sweep every `interval` seconds of wall time (at least 30 times the duration of the last write, so that writing
    costs < 3.5 % of the run).  If a deadline is set (Slurm end time minus a margin) a final checkpoint is written
    once it is passed and the process exits with status 75, so a time limit loses no finished bond."""

    def __init__(self, ck, outfn, rng, interval, deadline, log, kill_at=None):
        self.ck, self.outfn, self.rng, self.interval, self.deadline, self.log = ck, outfn, rng, interval, deadline, log
        self.kill_at = kill_at          # testing: (stage, sweep, dir, next) -> SIGKILL itself after that checkpoint
        self.ckmps, self.ckrec = os.path.join(ck, 'mps.npz'), os.path.join(ck, 'record.json')
        self.t_last = time.time()
        self.dt_write = 0.0
        self.n_mid = 0

    def save(self, mps, rec, mid=None, mirror=True):
        t0 = time.time()
        meta = {'format': CKPT_FORMAT, 'rec': rec, 'mid': mid, 'rng': self.rng.bit_generator.state}
        mps.save(self.ckmps, extra=json.dumps(meta))
        if mirror:
            write_json(self.ckrec, rec)
            write_json(self.outfn, rec)
        if mid is not None:
            write_json(os.path.join(self.ck, 'mid.json'), {'pos': rec['pos'], 'dir': mid['state']['dir'],
                                                          'next': mid['state']['next'], 't_sweep': mid['state']['t'],
                                                          'time': time.strftime('%Y-%m-%d %H:%M:%S')})
        else:
            try:
                os.remove(os.path.join(self.ck, 'mid.json'))
            except FileNotFoundError:
                pass
        self.t_last = time.time()
        self.dt_write = self.t_last - t0
        return self.dt_write

    def hook(self, mps, rec):
        si, sw = rec['pos']

        def h(state):
            now = time.time()
            late = self.deadline is not None and now >= self.deadline
            kill = self.kill_at is not None and self.kill_at == (si, sw, state['dir'], state['next'])
            if late or kill or now - self.t_last >= max(self.interval, 30 * self.dt_write):
                dt = self.save(mps, rec, mid={'stage': si, 'sweep': sw, 'state': state}, mirror=False)
                self.n_mid += 1
                self.log('[%s] mid-sweep checkpoint: stage %d sweep %d, next bond %d (%s), %.0fs into the sweep, '
                         'write %.1fs' % (rec['tag'], si, sw, state['next'], state['dir'], state['t'], dt))
                if late:
                    self.log('[%s] deadline reached: checkpoint written, exiting (75) for resubmission' % rec['tag'])
                    sys.exit(75)
                if kill:
                    self.log('[%s] test: SIGKILL at stage %d sweep %d %s bond %d' % ((rec['tag'],) + self.kill_at))
                    os.kill(os.getpid(), signal.SIGKILL)
        return h

    def check_deadline(self, mps, rec):
        """At a sweep / stage boundary (just after a checkpoint): stop if the deadline is passed."""
        if self.deadline is not None and time.time() >= self.deadline:
            self.log('[%s] deadline reached at a sweep boundary: exiting (75) for resubmission' % rec['tag'])
            sys.exit(75)


def slurm_deadline(margin):
    """Unix time of the Slurm job's end minus `margin` seconds (at most 10 % of the time left), or None outside
    Slurm / if unknown."""
    jid = os.environ.get('SLURM_JOB_ID')
    if not jid:
        return None
    try:
        import subprocess
        out = subprocess.run(['squeue', '-h', '-j', jid, '-o', '%e'], capture_output=True, text=True, timeout=60).stdout.strip()
        end = time.mktime(time.strptime(out, '%Y-%m-%dT%H:%M:%S'))
        return end - min(margin, 0.1 * max(end - time.time(), 0.0))     # short (test) jobs: 10 % of the time left
    except Exception:
        return None


def _owner_alive(lk):
    """True if the process / Slurm job recorded in a lock file is still alive."""
    import socket
    import subprocess
    jid = lk.get('job')
    if jid:
        if jid == os.environ.get('SLURM_JOB_ID'):
            return False                      # our own job (requeue / second run in the same job)
        try:
            out = subprocess.run(['squeue', '-h', '-j', str(jid), '-o', '%T'], capture_output=True, text=True,
                                 timeout=60).stdout.strip()
        except Exception:
            return True                       # cannot tell: be safe
        return out in ('RUNNING', 'PENDING', 'CONFIGURING', 'COMPLETING', 'SUSPENDED', 'REQUEUED', 'RESIZING')
    if lk.get('host') == socket.gethostname():
        try:
            os.kill(int(lk['pid']), 0)
            return int(lk['pid']) != os.getpid()
        except (OSError, ValueError, KeyError):
            return False
    return True                               # another host without Slurm: cannot tell


def take_lock(ck, tag):
    """Refuse to run a tag whose checkpoint directory is in use by a live job/process (no duplicate runs)."""
    import socket
    fn = os.path.join(ck, 'lock.json')
    if os.path.exists(fn):
        try:
            lk = json.load(open(fn))
        except Exception:
            lk = {}
        if lk and _owner_alive(lk):
            raise RuntimeError('[%s] checkpoint directory in use by %s; refusing to run a duplicate' % (tag, lk))
    write_json(fn, {'job': os.environ.get('SLURM_JOB_ID'), 'host': socket.gethostname(), 'pid': os.getpid(),
                    'time': time.strftime('%Y-%m-%d %H:%M:%S')})


def run_one(run, outdir, ckpt_root, log=print, interval=3600.0, deadline=None, kill_at=None):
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
    take_lock(ck, tag)
    seed = run.get('seed', 0)
    rng = np.random.default_rng(seed)
    mid = None
    got = load_checkpoint(ck)
    if got is not None:
        mps, rec, mid, rng_state, fmt = got
        if rng_state is not None:
            rng.bit_generator.state = rng_state
        if mid is not None and (mid['stage'], mid['sweep']) != tuple(rec['pos']):
            raise ValueError('inconsistent mid-sweep checkpoint %s vs pos %s' % (mid, rec['pos']))
        rec['mid_begun'] = mid is not None
        _check_ladder(rec, run, log)
        rec.pop('mid_begun')
        if rec.get('status') == 'done':
            if rec['pos'][0] >= len(ladder):
                log('[%s] already done' % tag)
                write_json(outfn, rec)
                return rec
            rec['status'] = 'running'
            log('[%s] plan extended beyond the finished ladder' % tag)
        if mid is not None:
            log('[%s] resuming at stage %d sweep %d mid-sweep: next bond %d (%s), %.0fs of the sweep done (format %d)' % (
                tag, rec['pos'][0], rec['pos'][1], mid['state']['next'], mid['state']['dir'], mid['state']['t'], fmt))
        else:
            log('[%s] resuming at stage %d sweep %d (format %d)' % (tag, rec['pos'][0], rec['pos'][1], fmt))
    else:
        rec = {'tag': tag, 'run': run, 'J': J, 'h': h, 'shift': shift, 'hist': [], 'stages': [],
               'pos': [0, 0], 'status': 'running', 'code': 'z2mps.py (independent numpy Z2 two-site DMRG)'}
        mps = init_state(run, rng)
    dm = Z.DMRG(mps, mpo, next_bond=None if mid is None else mid['state']['next'])
    cp = Checkpointer(ck, outfn, rng, interval, deadline, log, kill_at)
    t_start = time.time() - (mid['state']['t'] if mid is not None else 0.0)
    while rec['pos'][0] < len(ladder):
        si, sw = rec['pos']
        chi, smin, smax, tol, noise = ladder[si]
        if rec.get('pending_stage_end') is None and mid is None and sw > 0 and sw >= smax:
            # the plan was changed to fewer sweeps than this stage has already done: end the stage now
            log('[%s] stage %d (chi=%d) already has %d sweeps >= the new maximum %d: ending it' % (tag, si, chi, sw, smax))
            rec['pending_stage_end'] = []
        if rec.get('pending_stage_end') is None:
            r = dm.sweep(chi, tol, noise, rng, state=None if mid is None else mid['state'], hook=cp.hook(dm.mps, rec))
            mid = None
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
            rec['pos'] = [si, sw]
            if done_stage:
                rec['pending_stage_end'] = Ssw      # the measurement below starts from this saved state
            rec['t_wall'] = rec.get('t_wall', 0) + (time.time() - t_start)
            t_start = time.time()
            dt = cp.save(dm.mps, rec)
            log('[%s] end-of-sweep checkpoint written (%.1fs)' % (tag, dt))
            cp.check_deadline(dm.mps, rec)
            if not done_stage:
                continue
        # ---- stage end: measurements on the state after the stage's last sweep
        r = rec['hist'][-1]
        Ssw = rec.pop('pending_stage_end')
        sw = rec['pos'][1]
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
        rec['t_wall'] = rec.get('t_wall', 0) + (time.time() - t_start)
        t_start = time.time()
        if rec['pos'][0] >= len(ladder):
            rec['status'] = 'done'
        dt = cp.save(dm.mps, rec)
        log('[%s] stage-end checkpoint written (%.1fs)' % (tag, dt))
        cp.check_deadline(dm.mps, rec)
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--plan', required=True)
    ap.add_argument('--out', default='../results')
    ap.add_argument('--ckpt-root', default=os.path.expanduser('~/cd-conjecture/ckpt/d2c2_20261211'))
    ap.add_argument('--only', default=None, help='comma-separated tags')
    ap.add_argument('--ckpt-interval', type=float, default=3600.0,
                    help='seconds of wall time between mid-sweep checkpoints (default 3600)')
    ap.add_argument('--stop-margin', type=float, default=1800.0,
                    help='under Slurm: write a last checkpoint and exit (75) this many seconds before the job end')
    ap.add_argument('--stop-after', type=float, default=None,
                    help='(testing) deadline this many seconds after start instead of the Slurm end time')
    ap.add_argument('--test-kill-at', default=None, help='(testing) STAGE,SWEEP,DIR,BOND: SIGKILL itself right after '
                    'the mid-sweep checkpoint at that position')
    a = ap.parse_args()
    kill_at = None
    if a.test_kill_at:
        k = a.test_kill_at.split(',')
        kill_at = (int(k[0]), int(k[1]), k[2], int(k[3]))
    deadline = time.time() + a.stop_after if a.stop_after is not None else slurm_deadline(a.stop_margin)
    print('slurm deadline:', time.strftime('%Y-%m-%d %H:%M:%S', time.localtime(deadline)) if deadline else None,
          'ckpt interval: %.0fs' % a.ckpt_interval, flush=True)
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
        rec = run_one(run, a.out, a.ckpt_root, log=lambda s: print(time.strftime('%H:%M:%S'), s, flush=True),
                      interval=a.ckpt_interval, deadline=deadline, kill_at=kill_at)


if __name__ == '__main__':
    main()
