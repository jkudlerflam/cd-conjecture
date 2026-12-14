"""Writes plans/*.json and jobs/*.job.json (run once, locally; plain python, no numpy)."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
REL = 'contrib/typhon_d2_c2_reproduction_20261211'

MODELS = {'p153c': {'name': 'p153c'},
          'sym40': {'name': 'sym40_n316'},
          'four': {'name': 'fourterm', 'delta': 3 / 16, 'hfield': 1.783}}

BASE = [[32, 2, 2, 1e-7, 1e-4], [64, 2, 2, 1e-8, 1e-5], [128, 2, 2, 1e-8, 1e-6], [256, 2, 4, 1e-9, 0.0],
        [384, 2, 4, 1e-9, 0.0], [512, 2, 4, 1e-9, 0.0], [768, 2, 4, 1e-9, 0.0]]
LAD = {'to768': BASE,
       'to1024': BASE + [[1024, 2, 4, 1e-9, 0.0]],
       'to1536': BASE + [[1024, 2, 3, 1e-9, 0.0], [1536, 2, 3, 1e-9, 0.0]],
       'to2048': BASE + [[1024, 2, 3, 1e-9, 0.0], [1536, 2, 3, 1e-9, 0.0], [2048, 2, 2, 1e-9, 0.0]]}
# particle numbers for product starts (repository's prod starts used the same numbers)
NPROD = {('p153c', 128, 0): 30, ('p153c', 128, 1): 29, ('p153c', 256, 0): 58, ('p153c', 256, 1): 57,
         ('sym40', 128, 0): 26, ('sym40', 128, 1): 27, ('sym40', 256, 0): 52, ('sym40', 256, 1): 51}


def run(m, L, P, init, lad, seed, measure=True):
    kind = init.split(':')[0]
    tag = '%s_L%d_P%d_%s%s' % (m, L, P, kind, seed if kind == 'rand' else init.split(':')[1])
    return dict(tag=tag, model=MODELS[m], L=L, P=P, init=init, seed=seed, ladder=LAD[lad], measure=measure, stop=[max(1e-9, 1e-11 * L), 2e-4],
                var_chi=256 if L <= 256 else 768)


JOBS = {}
for m, s0 in (('p153c', 1530), ('sym40', 4000)):
    for P in (0, 1):
        JOBS['%s_L128_P%d' % (m, P)] = (
            [run(m, 128, P, 'rand:%d:16' % (s0 + 10 + P), 'to1024', s0 + 10 + P),
             run(m, 128, P, 'prod:%d' % NPROD[(m, 128, P)], 'to1024', s0 + 20 + P)],
            dict(cpus=16, mem='28G', time='3-00:00:00', qos='medium'))
        JOBS['%s_L256_P%d' % (m, P)] = (
            [run(m, 256, P, 'rand:%d:16' % (s0 + 30 + P), 'to1536', s0 + 30 + P)],
            dict(cpus=16, mem='100G', time='3-00:00:00', qos='medium'))
    JOBS['%s_L256_seeds' % m] = (
        [run(m, 256, P, 'prod:%d' % NPROD[(m, 256, P)], 'to768', s0 + 40 + P, measure=False) for P in (0, 1)],
        dict(cpus=16, mem='28G', time='3-00:00:00', qos='medium'))
# L = 512: the repository's ground branch (p153c even, sym40_n316 odd at L = 512).
# Ladder revised 2026-12-14 (README "L = 512 plan"): stages 32..512 as run; then one sweep at chi = 768, two at
# 1024 (phase 1, job file <name>), and one at 1536 (phase 2, job file <name>_x1536, the same plan extended).
# A sweep costs ~17 h at chi = 768, ~26 h at 1024 and ~55 h at 1536 here.
L512_HEAD = BASE[:6]
L512_P1 = L512_HEAD + [[768, 1, 1, 1e-9, 0.0], [1024, 2, 2, 1e-9, 0.0]]
L512_P2 = L512_P1 + [[1536, 1, 1, 1e-9, 0.0]]
for name, m, P, seed in (('p153c_L512_P0', 'p153c', 0, 1650), ('sym40_L512_P1', 'sym40', 1, 4151)):
    for suffix, lad, mem in (('', L512_P1, '100G'), ('_x1536', L512_P2, '230G')):
        r = run(m, 512, P, 'rand:%d:16' % seed, 'to1536', seed)
        r['ladder'] = lad
        JOBS[name + suffix] = ([r], dict(cpus=16, mem=mem, time='3-00:00:00', qos='medium'))
# four-term chain
JOBS['four_L128'] = ([run('four', 128, P, 'rand:%d:16' % (7000 + 10 * k + P), 'to1024', 7000 + 10 * k + P)
                      for P in (0, 1) for k in (0, 1)],
                     dict(cpus=16, mem='28G', time='3-00:00:00', qos='medium'))
for P in (0, 1):
    JOBS['four_L256_P%d' % P] = ([run('four', 256, P, 'rand:%d:16' % (7100 + P), 'to1536', 7100 + P)],
                                 dict(cpus=16, mem='100G', time='3-00:00:00', qos='medium'))

os.makedirs(os.path.join(HERE, 'plans'), exist_ok=True)
os.makedirs(os.path.join(HERE, 'jobs'), exist_ok=True)
for name, (runs, res) in JOBS.items():
    pf = 'plans/%s.json' % name
    with open(os.path.join(HERE, pf), 'w') as f:
        json.dump({'runs': runs}, f, indent=1)
    job = {'files': [REL + '/z2mps.py', REL + '/run.py', REL + '/' + pf],
           'command': ['python', REL + '/run.py', '--plan', REL + '/' + pf, '--out', '../results'],
           'seed': {r['tag']: r['seed'] for r in runs},
           'resources': {'cpus-per-task': res['cpus'], 'mem': res['mem'], 'time': res['time'], 'qos': res['qos']}}
    with open(os.path.join(HERE, 'jobs/%s.job.json' % name), 'w') as f:
        json.dump(job, f, indent=1)
smoke = {'files': [REL + '/z2mps.py', REL + '/run.py', REL + '/smoke.py', REL + '/bench.py'],
         'command': ['bash', '-c', 'python %s/bench.py 512 1024 1536 && python %s/smoke.py ../results' % (REL, REL)],
         'seed': {'ed': 7, 'smoke_p153c_L64_P0': 11, 'smoke_p153c_L64_P1': 12, 'smoke_p153c_L64_P0_prod': 13,
                  'smoke_four_L32_P0': 14, 'smoke_four_L64_P0': 15},
         'resources': {'cpus-per-task': 16, 'mem': '32G', 'time': '04:00:00', 'qos': 'short'}}
with open(os.path.join(HERE, 'jobs/smoke.job.json'), 'w') as f:
    json.dump(smoke, f, indent=1)
print(sorted(JOBS))
