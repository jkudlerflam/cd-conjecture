import sys, json, time
import numpy as np
from seeds import SEEDS
from composite import run
name = sys.argv[1]; L = int(sys.argv[2]); R = int(sys.argv[3]); lam = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
q, seeds = SEEDS[name]
seeds = {k: [lam * w for w in v] for k, v in seeds.items()}
t0 = time.time()
rep, extra = run(q, L, seeds, R, verbose=False)
rep['time_s'] = time.time() - t0; rep['seed'] = name; rep['lam'] = lam
print({k: v for k, v in rep.items() if 'resid' in k or 'change' in k})
for e in rep['span_gt_R']:
    if np.hypot(*e['amp']) > 1e-9:
        print('  span>R', e['inp'], e['out'], e['kind'], np.round(e['amp'], 6), e['count'])
json.dump(rep, open(f'seed_{name}_L{L}_R{R}_lam{lam}.json', 'w'), indent=1, default=str)
print('time', rep['time_s'])
