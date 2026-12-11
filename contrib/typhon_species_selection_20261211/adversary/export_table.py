"""Export the stored per-content ring energies (prod > smoke > ref) to energies_table.json for the LP job."""
import json, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from adv_thresholds import load
E = load()
json.dump({f'{n},{N}': {','.join(map(str, p)): e for p, e in d.items()} for (n, N), d in E.items()},
          open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'energies_table.json'), 'w'))
print(len(E), sum(len(d) for d in E.values()))
