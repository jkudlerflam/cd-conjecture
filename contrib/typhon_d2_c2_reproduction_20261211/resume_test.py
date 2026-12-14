"""Interrupt-and-resume test for run.py checkpoints (Claude Opus 5.5 subagents, 2026-12-11; mid-sweep version
2026-12-14).

usage: python resume_test.py OUT [LEGACY_DIR [CKPT_DIR ...]]

All runs use the same plan (p153c, L = 40, odd sector, chi 16 (noise 1e-4), 32, 48, 64) and seed.
A   the full ladder in one process (default checkpoint interval: no mid-sweep checkpoint is written).
B   SIGKILLed twice right after a mid-sweep checkpoint (run.py --test-kill-at): in the right half of sweep 1 of the
    noisy chi = 16 stage (tests the saved rng state) and in the left half of sweep 1 of chi = 48; after each kill
    the command is rerun and must log "resuming ... mid-sweep" at that bond.
F   external SIGKILLs at pseudo-random times (2-5 s after each start; up to 8 kills), with --ckpt-interval 0
    (a checkpoint every ~30 write-times, so kills also land inside checkpoint writes); then run to completion.
C   deadline stop: --stop-after 4 s makes the process write a checkpoint and exit with status 75 inside a sweep;
    rerun (with --stop-after 6, then without) until done.
D   legacy compatibility: the 2026-12-11 code (LEGACY_DIR, end-of-sweep format-1 checkpoints) is SIGKILLed after its
    checkpoint reads stage 2 sweep 1; the new code resumes from that checkpoint and finishes.
E   plan extension: the ladder cut after the first stage runs to 'done'; the full plan then continues it.
G   plan shrink: killed after sweep 0 of chi = 48, resumed with that stage's maximum cut to one sweep; must equal an
    uninterrupted run of the shrunk plan.  H: a plan that changes a finished stage is refused.
I   a second process on a checkpoint directory held by a live process is refused; a stale lock is taken over.
L   (if LEGACY_DIR) the legacy code's uninterrupted run: the new code must reproduce it (numerics unchanged).
Pass: every final energy, entropy profile, density and variance equals A's to <= 1e-10 (they are expected to be
bit-identical), the sweep histories have the same (chi, sweep) sequence and energies, and all resume lines appear.
Every further CKPT_DIR (a production checkpoint directory) is opened read-only with run.load_checkpoint: the
format, position and status are reported and every tensor block is read and checked against the bond dimensions;
directories with mps.npz below 2 GB are also loaded fully and their energy recomputed by a full contraction.
Writes OUT/resume_test.json; exit status 0 on pass.
"""
import json
import os
import shutil
import signal
import subprocess
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else '../results')
LEGACY = sys.argv[2] if len(sys.argv) > 2 and sys.argv[2] != '-' else None
PROD = sys.argv[3:]
WORK = os.path.join(OUT, 'resume_work')
shutil.rmtree(WORK, ignore_errors=True)
os.makedirs(WORK)
LAD = [[16, 2, 2, 1e-8, 1e-4], [32, 2, 3, 1e-10, 0.0], [48, 2, 3, 1e-10, 0.0], [64, 2, 3, 1e-10, 0.0]]
TOL = 1e-10
sys.path.insert(0, HERE)
os.environ.pop('SLURM_JOB_ID', None)       # the test processes use --stop-after, not the job's own deadline


def plan(tag, ladder):
    fn = os.path.join(WORK, tag + '_' + '_'.join('%d-%d-%d' % tuple(x[:3]) for x in ladder) + '.json')
    run = dict(tag=tag, model={'name': 'p153c'}, L=40, P=1, init='rand:77:16', seed=77, ladder=ladder,
               measure=True, var_chi=32, stop=[1e-12, 1e-7])
    json.dump({'runs': [run]}, open(fn, 'w'))
    return fn


def cmd(pfn, name, *extra, code=HERE):
    ck, out = os.path.join(WORK, 'ck' + name), os.path.join(WORK, 'out' + name)
    return [sys.executable, os.path.join(code, 'run.py'), '--plan', pfn, '--out', out, '--ckpt-root', ck] + list(extra)


def final(name):
    return json.load(open(os.path.join(WORK, 'out' + name, 'rt.json')))


def run_ok(c, expect=0):
    p = subprocess.run(c, capture_output=True, text=True)
    assert p.returncode == expect, (p.returncode, p.stdout[-3000:], p.stderr[-3000:])
    return p.stdout


def kill_when(c, cond, poll=0.02):
    """Start c, SIGKILL it as soon as cond() is true; returns the value of cond at the kill."""
    p = subprocess.Popen(c, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    hit = None
    while p.poll() is None:
        try:
            hit = cond()
        except Exception:
            hit = None
        if hit:
            os.kill(p.pid, signal.SIGKILL)
            break
        time.sleep(poll)
    p.wait()
    assert hit, 'process finished before the kill condition'
    return hit


def self_killed(c):
    """Run c, which must SIGKILL itself (--test-kill-at); returns its stdout."""
    p = subprocess.run(c, capture_output=True, text=True)
    assert p.returncode == -signal.SIGKILL, (p.returncode, p.stdout[-3000:], p.stderr[-3000:])
    return p.stdout


def cmp(X, Y):
    sx, sy = X['stages'][-1], Y['stages'][-1]
    hx = [(h['chi'], h['sweep']) for h in X['hist']]
    hy = [(h['chi'], h['sweep']) for h in Y['hist']]
    dEh = max(abs(a['E_phys'] - b['E_phys']) for a, b in zip(X['hist'], Y['hist'])) if hx == hy else None
    dSh = max(abs(a['Sbar6'] - b['Sbar6']) for a, b in zip(X['hist'], Y['hist'])) if hx == hy else None
    dst = max(abs(a['E_phys'] - b['E_phys']) + abs(a['Sbar6'] - b['Sbar6'])
              for a, b in zip(X['stages'], Y['stages'])) if len(X['stages']) == len(Y['stages']) else None
    return dict(dE=abs(sx['E_phys'] - sy['E_phys']), dE_check=abs(sx['E_check_phys'] - sy['E_check_phys']),
                dS_max=float(np.max(np.abs(np.array(sx['S']) - np.array(sy['S'])))),
                dn_max=float(np.max(np.abs(np.array(sx['n']) - np.array(sy['n'])))),
                dvar=abs(sx['variance'] - sy['variance']),
                dG1=float(np.max(np.abs(np.array(sx['corr']['ref10']['G1_re']) - np.array(sy['corr']['ref10']['G1_re'])))),
                hist_same=hx == hy, dE_hist=dEh, dS6_hist=dSh, d_stages=dst,
                nstages=(len(X['stages']), len(Y['stages'])), status=(X['status'], Y['status']))


def passed(v):
    return (v['hist_same'] and v['nstages'][0] == v['nstages'][1] == len(LAD) and v['status'] == ('done', 'done')
            and max(v['dE'], v['dE_check'], v['dS_max'], v['dn_max'], v['dvar'], v['dG1'], v['dE_hist'],
                    v['dS6_hist'], v['d_stages']) <= TOL)


res = {'tol': TOL}
pfull = plan('rt', LAD)
t0 = time.time()
# A: one go
run_ok(cmd(pfull, 'A'))
A = final('A')
res['A_E'] = A['stages'][-1]['E_phys']
res['t_A'] = time.time() - t0

# B: two SIGKILLs right after mid-sweep checkpoints (noisy stage, right half; chi = 48 sweep 1, left half)
K1, K2 = (0, 1, 'right', 17), (2, 1, 'left', 11)
ob1 = self_killed(cmd(pfull, 'B', '--test-kill-at', '%d,%d,%s,%d' % K1))
ob2 = self_killed(cmd(pfull, 'B', '--test-kill-at', '%d,%d,%s,%d' % K2))
oB = run_ok(cmd(pfull, 'B'))
B = final('B')
res['B_kills'] = [l for o in (ob1, ob2) for l in o.splitlines() if 'SIGKILL' in l]
res['B_resume_lines'] = [l for o in (ob2, oB) for l in o.splitlines() if 'resuming' in l]
mid_ok = (len(res['B_kills']) == 2 and len(res['B_resume_lines']) == 2
          and 'stage 0 sweep 1 mid-sweep: next bond 17 (right)' in res['B_resume_lines'][0]
          and 'stage 2 sweep 1 mid-sweep: next bond 11 (left)' in res['B_resume_lines'][1])
res['B_resume_lines_ok'] = mid_ok

# F: external SIGKILLs at pseudo-random times, then completion
rngF = np.random.default_rng(2026)
nF, oF = 0, ''
while nF < 8:
    p = subprocess.Popen(cmd(pfull, 'F', '--ckpt-interval', '0'), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         text=True)
    try:
        out, _ = p.communicate(timeout=float(rngF.uniform(2, 5)))
        oF += out
        break                      # finished before the kill
    except subprocess.TimeoutExpired:
        os.kill(p.pid, signal.SIGKILL)
        out, _ = p.communicate()
        oF += out
        nF += 1
oF += run_ok(cmd(pfull, 'F', '--ckpt-interval', '0'))
F = final('F')
res['F_kills'] = nF
res['F_resume_lines'] = [l for l in oF.splitlines() if 'resuming' in l]
res['F_mid_resumes'] = sum('mid-sweep' in l for l in res['F_resume_lines'])

# C: deadline stop inside a sweep, status 75, then resume
oc1 = run_ok(cmd(pfull, 'C', '--ckpt-interval', '1e9', '--stop-after', '4'), expect=75)
oc2 = run_ok(cmd(pfull, 'C', '--ckpt-interval', '1e9', '--stop-after', '6'), expect=75)
oc3 = run_ok(cmd(pfull, 'C'))
C = final('C')
res['C_lines'] = [l for o in (oc1, oc2, oc3) for l in o.splitlines() if 'deadline' in l or 'resuming' in l]
c_ok = sum('deadline reached' in l for l in res['C_lines']) == 2 and sum('resuming' in l for l in res['C_lines']) == 2

# E: plan extension (finished short plan, then the full plan)
run_ok(cmd(plan('rt', LAD[:1]), 'E'))
rcE = json.load(open(os.path.join(WORK, 'ckE', 'rt', 'record.json')))
assert rcE['status'] == 'done' and rcE['pos'] == [1, 0]
oE = run_ok(cmd(pfull, 'E'))
E = final('E')
res['E_lines'] = [l for l in oE.splitlines() if 'resuming' in l or 'plan' in l]
e_ok = any('plan extended' in l for l in res['E_lines']) and any('resuming at stage 1 sweep 0' in l for l in res['E_lines'])

# G: plan shrink: killed after sweep 0 of chi = 48 (max 3), resumed with that stage's maximum cut to 1 sweep; must
#    equal an uninterrupted run of the shrunk plan (A2).  H: a plan that changes a finished stage is refused.
LAD2 = [list(x) for x in LAD]
LAD2[2][2] = 1
p2 = plan('rt2', LAD2)
run_ok(cmd(p2, 'A2'))
A2 = json.load(open(os.path.join(WORK, 'outA2', 'rt2.json')))
pG = plan('rt2', LAD)
recG = os.path.join(WORK, 'ckG', 'rt2', 'record.json')
kG = kill_when(cmd(pG, 'G'), lambda: (lambda r: list(r['pos']) if r['pos'] == [2, 1] else None)(json.load(open(recG))))
oG = run_ok(cmd(p2, 'G'))
G = json.load(open(os.path.join(WORK, 'outG', 'rt2.json')))
res['G_killed_at'] = kG
res['G_lines'] = [l for l in oG.splitlines() if 'resuming' in l or 'plan' in l or 'ending it' in l]
g_ok = any('ending it' in l for l in res['G_lines'])
LAD3 = [list(x) for x in LAD]
LAD3[0][1] = 3
pH = subprocess.run(cmd(plan('rt2', LAD3), 'G'), capture_output=True, text=True)
res['H_refused'] = pH.returncode != 0 and 'plan changes finished stage' in pH.stderr
res['G_ok'] = g_ok
# I: a second process on a checkpoint directory in use by a live one is refused
pI = subprocess.Popen(cmd(pfull, 'I'), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
lockI = os.path.join(WORK, 'ckI', 'rt', 'lock.json')
while not os.path.exists(lockI) and pI.poll() is None:
    time.sleep(0.05)
pI2 = subprocess.run(cmd(pfull, 'I'), capture_output=True, text=True)
alive = pI.poll() is None
os.kill(pI.pid, signal.SIGKILL)
pI.wait()
res['I_duplicate_refused'] = alive and pI2.returncode != 0 and 'refusing to run a duplicate' in pI2.stderr
pI3 = subprocess.run(cmd(pfull, 'I', '--stop-after', '0'), capture_output=True, text=True)   # stale lock is taken over
res['I_stale_lock_ok'] = pI3.returncode in (0, 75) and 'refusing' not in pI3.stderr
res['B_vs_A'] = cmp(A, B)
res['C_vs_A'] = cmp(A, C)
res['E_vs_A'] = cmp(A, E)
res['F_vs_A'] = cmp(A, F)
f_ok = nF >= 3 and res['F_mid_resumes'] >= 1
res['G_vs_A2'] = cmp(A2, G)
ok = (mid_ok and c_ok and e_ok and f_ok and g_ok and res['H_refused'] and res['I_duplicate_refused'] and res['I_stale_lock_ok']
      and all(passed(res[k]) for k in ('B_vs_A', 'C_vs_A', 'E_vs_A', 'F_vs_A', 'G_vs_A2')))

if LEGACY:
    # L: legacy uninterrupted; D: legacy killed at an end-of-sweep checkpoint, resumed by the new code
    run_ok(cmd(pfull, 'L', code=LEGACY))
    Lg = final('L')
    recD = os.path.join(WORK, 'ckD', 'rt', 'record.json')
    kD = kill_when(cmd(pfull, 'D', code=LEGACY),
                   lambda: (lambda r: list(r['pos']) if r['pos'] == [2, 1] else None)(json.load(open(recD))))
    oD = run_ok(cmd(pfull, 'D'))
    D = final('D')
    res['D_killed_at'] = kD
    res['D_resume_lines'] = [l for l in oD.splitlines() if 'resuming' in l]
    d_ok = any('resuming at stage 2 sweep 1 (format 1)' in l for l in res['D_resume_lines'])
    res['L_vs_A'] = cmp(A, Lg)
    res['D_vs_A'] = cmp(A, D)
    ok = ok and d_ok and passed(res['L_vs_A']) and passed(res['D_vs_A'])
    res['D_resume_ok'] = d_ok
res['C_ok'], res['E_ok'], res['F_ok'] = c_ok, e_ok, f_ok

# read-only production checkpoints
import run as R  # noqa: E402
import z2mps as Z  # noqa: E402
res['prod'] = {}
for ck in PROD:
    info = {}
    t1 = time.time()
    got = R.load_checkpoint(ck, load_mps=False)
    _, rec, mid, rngs, fmt = got
    info.update(format=fmt, pos=rec['pos'], status=rec['status'], n_hist=len(rec['hist']), n_stages=len(rec['stages']),
                last_hist_E=rec['hist'][-1]['E_phys'], mid=mid is not None)
    fn = os.path.join(ck, 'mps.npz')
    info['bytes'] = os.path.getsize(fn)
    with np.load(fn, allow_pickle=False) as z:
        L, P = int(z['L']), int(z['P'])
        D = [list(map(int, r)) for r in z['D']]
        nblk, bad = 0, 0
        for key in z.files:
            if key.startswith('A_'):
                i, p, s = map(int, key.split('_')[1:])
                a = z[key]
                nblk += 1
                if a.shape != (D[i][p], D[i + 1][p ^ s]) or not np.all(np.isfinite(a)):
                    bad += 1
                del a
    info.update(L=L, P=P, Dmax=max(max(d) for d in D), blocks=nblk, bad_blocks=bad)
    if info['bytes'] < 2.0e9:
        mps, rec2, _, _, _ = R.load_checkpoint(ck)
        mpo, J, h, shift = Z.model(rec2['run']['model'])
        nrm = Z.expectation_mpo(mps, Z.MPO({}, {}, 1.0 / L)).real      # = <psi|psi>
        e = Z.expectation_mpo(mps, mpo).real / nrm - L * shift
        info.update(norm=nrm, E_full=e)
        if rec2['pos'][1] == 0 and rec2['stages']:     # saved after a stage measurement: same state as E_check
            info.update(ref='stages[-1].E_check_phys', dE=e - rec2['stages'][-1]['E_check_phys'], dE_tol=1e-9)
        else:                                          # saved after a sweep: Davidson energy before the last split
            info.update(ref='hist[-1].E_phys', dE=e - rec2['hist'][-1]['E_phys'], dE_tol=1e-7)
    info['t'] = time.time() - t1
    prod_ok = bad == 0 and nblk > 0 and (('E_full' not in info) or (abs(info['dE']) < info['dE_tol']
                                                                   and abs(info['norm'] - 1) < 1e-10))
    info['ok'] = bool(prod_ok)
    ok = ok and prod_ok
    res['prod'][ck] = info
    print(json.dumps({ck: info}), flush=True)

res['pass'] = bool(ok)
res['t_total'] = time.time() - t0
print(json.dumps(res, indent=1))
json.dump(res, open(os.path.join(OUT, 'resume_test.json'), 'w'), indent=1)
for n in ('A', 'A2', 'B', 'C', 'D', 'E', 'F', 'G', 'I', 'L'):
    shutil.rmtree(os.path.join(WORK, 'ck' + n), ignore_errors=True)
sys.exit(0 if ok else 1)
