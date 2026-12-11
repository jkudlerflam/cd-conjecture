import sys, json, time
from seeds import SEEDS
from composite import run
name = sys.argv[1]; L = int(sys.argv[2]); R = int(sys.argv[3]); lam = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
q, seeds = SEEDS[name]
seeds = {k: [lam * w for w in v] for k, v in seeds.items()}
t0 = time.time()
rep, extra = run(q, L, seeds, R)
rep['time_s'] = time.time() - t0; rep['seed'] = name; rep['lam'] = lam
json.dump(rep, open(f'seed_{name}_L{L}_R{R}_lam{lam}.json', 'w'), indent=1, default=str)
print('time', rep['time_s'])
