"""Lambda-scaling of the span>R content for one random seed (separates linear from quadratic composite effects)."""
import sys, json
import numpy as np
from scan_random import random_seed
from composite import run
q, L, R = map(int, sys.argv[1:4]); orders = [int(x) for x in sys.argv[4].split(',')]; idx = int(sys.argv[5])
anyp = len(sys.argv) > 6 and sys.argv[6] == 'anyparity'
lams = [1e-3, 3e-3, 1e-2, 3e-2]
rng = np.random.default_rng(1000 * q + 100 * R + sum(orders) + (7 if anyp else 0))
for s in range(idx + 1):
    base = {o: random_seed(q, R, o, rng, 1.0, anyp)[0] for o in orders}
out = {}
for lam in lams:
    rep, _ = run(q, L, {o: [lam * w] for o, w in base.items()}, R, verbose=False)
    ex = {str((e['inp'], e['out'])): float(np.hypot(*e['amp'])) for e in rep['span_gt_R'] if e['kind'] == 'EXCHANGE'}
    na = max([float(np.hypot(*e['amp'])) for e in rep['span_gt_R'] if e['kind'] == 'Na_changing'] + [0])
    out[lam] = dict(exchange=ex, max_Na_changing=na)
    print('lam', lam, 'max exchange', max(ex.values(), default=0), 'max exch/lam^2', max(ex.values(), default=0) / lam ** 2,
          'max Na-changing/lam', na / lam, flush=True)
json.dump(out, open(f'scaling_q{q}_L{L}_R{R}_a{sys.argv[4]}_seed{idx}.json', 'w'), indent=1)
