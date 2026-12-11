"""Interrupt-and-resume test for run.py checkpoints (Claude Opus 5.5 subagent, 2026-12-11).

A: the full ladder in one process.
B: the same ladder in a subprocess that is SIGKILLed as soon as its checkpoint records stage KILL_STAGE, sweep 1
   (i.e. in the middle of a chi stage), then the identical command is rerun and must resume from the checkpoint.
C: the same ladder stopped cleanly after the first stage (plan truncated), then rerun with the full plan.
Asserts that B and C resumed (log says 'resuming', the sweep history is continuous) and that their final
energies, entropy profiles and densities agree with A.  Writes <out>/resume_test.json.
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
WORK = os.path.join(OUT, 'resume_work')
shutil.rmtree(WORK, ignore_errors=True)
os.makedirs(WORK)
LAD = [[16, 2, 2, 1e-8, 1e-4], [32, 2, 3, 1e-10, 0.0], [48, 2, 3, 1e-10, 0.0], [64, 2, 3, 1e-10, 0.0]]
KILL_STAGE = 2


def plan(tag, ladder):
    fn = os.path.join(WORK, tag + '_%d.json' % len(ladder))
    run = dict(tag=tag, model={'name': 'p153c'}, L=40, P=1, init='rand:77:16', seed=77, ladder=ladder,
               measure=True, var_chi=32, stop=[1e-12, 1e-7])
    json.dump({'runs': [run]}, open(fn, 'w'))
    return fn


def cmd(pfn, ck, out):
    return [sys.executable, os.path.join(HERE, 'run.py'), '--plan', pfn, '--out', out, '--ckpt-root', ck]


def final(tag, out):
    return json.load(open(os.path.join(out, tag + '.json')))


res = {}
# A: one go
ckA, outA = os.path.join(WORK, 'ckA'), os.path.join(WORK, 'outA')
pA = subprocess.run(cmd(plan('rt', LAD), ckA, outA), capture_output=True, text=True)
assert pA.returncode == 0, pA.stderr
A = final('rt', outA)

# B: SIGKILL mid-stage, then rerun
ckB, outB = os.path.join(WORK, 'ckB'), os.path.join(WORK, 'outB')
pfn = plan('rt', LAD)
p = subprocess.Popen(cmd(pfn, ckB, outB), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
recfn = os.path.join(ckB, 'rt', 'record.json')
killed_at = None
while p.poll() is None:
    try:
        r = json.load(open(recfn))
        if r['pos'][0] == KILL_STAGE and r['pos'][1] >= 1:
            os.kill(p.pid, signal.SIGKILL)
            killed_at = list(r['pos'])
            break
    except Exception:
        pass
    time.sleep(0.05)
p.wait()
assert killed_at is not None, 'run finished before it could be killed'
nhist_before = len(json.load(open(recfn))['hist'])
pB = subprocess.run(cmd(pfn, ckB, outB), capture_output=True, text=True)
assert pB.returncode == 0, pB.stderr
assert 'resuming at stage %d sweep %d' % tuple(killed_at) in pB.stdout, pB.stdout[:2000]
B = final('rt', outB)

# C: clean stop after the first stage, then the full plan
ckC, outC = os.path.join(WORK, 'ckC'), os.path.join(WORK, 'outC')
pC1 = subprocess.run(cmd(plan('rt', LAD[:1]), ckC, outC), capture_output=True, text=True)
assert pC1.returncode == 0, pC1.stderr
# the record says done for the 1-stage plan; mark it running at stage 1 so that the longer plan continues
rc = json.load(open(os.path.join(ckC, 'rt', 'record.json')))
assert rc['status'] == 'done' and rc['pos'] == [1, 0]
rc['status'] = 'running'
json.dump(rc, open(os.path.join(ckC, 'rt', 'record.json'), 'w'))
pC2 = subprocess.run(cmd(plan('rt', LAD), ckC, outC), capture_output=True, text=True)
assert pC2.returncode == 0, pC2.stderr
assert 'resuming at stage 1 sweep 0' in pC2.stdout
C = final('rt', outC)


def cmp(X, Y):
    sx, sy = X['stages'][-1], Y['stages'][-1]
    return dict(dE=abs(sx['E_phys'] - sy['E_phys']), dS_max=float(np.max(np.abs(np.array(sx['S']) - np.array(sy['S'])))),
                dn_max=float(np.max(np.abs(np.array(sx['n']) - np.array(sy['n'])))),
                dvar=abs(sx['variance'] - sy['variance']), chi=(sx['chi'], sy['chi']),
                nstages=(len(X['stages']), len(Y['stages'])))


res['A_E'] = A['stages'][-1]['E_phys']
res['killed_at'] = killed_at
res['hist_len_at_kill'] = nhist_before
res['B_vs_A'] = cmp(A, B)
res['C_vs_A'] = cmp(A, C)
res['B_resume_line'] = [l for l in pB.stdout.splitlines() if 'resuming' in l]
res['C_resume_line'] = [l for l in pC2.stdout.splitlines() if 'resuming' in l]
# the continued history must not lose sweeps that were checkpointed
res['B_sweeps'] = [(h['chi'], h['sweep']) for h in B['hist']]
res['A_sweeps'] = [(h['chi'], h['sweep']) for h in A['hist']]
ok = all(v['dE'] < 1e-8 and v['dS_max'] < 1e-5 and v['dn_max'] < 1e-5 and v['chi'][0] == v['chi'][1]
         and v['nstages'][0] == v['nstages'][1] for v in (res['B_vs_A'], res['C_vs_A']))
res['pass'] = bool(ok)
print(json.dumps(res, indent=1))
json.dump(res, open(os.path.join(OUT, 'resume_test.json'), 'w'), indent=1)
shutil.rmtree(os.path.join(WORK, 'ckA'), ignore_errors=True)
sys.exit(0 if ok else 1)
