"""q=1 composite seed: W4 = n_x b^dag_{x+1} b_{x+5} + h.c. (range 6) and its mirror b^dag_{x+4} b_x n_{x+5} + h.c.
Intended path: {x,x+5} -(gap-3 cloud, eps)-> {x,x+5,x+8} -W4-> {x,x+1,x+8} -(F, eps)-> {x+1,x+8}."""
import sys, json
from rmicro import term
from composite import run
L = int(sys.argv[1]); R = int(sys.argv[2]); lam = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
seeds = {4: [term(6, lam, {0: 'N', 1: 'C', 5: 'A'}), term(6, lam, {4: 'C', 0: 'A', 5: 'N'})]}
rep, extra = run(1, L, seeds, R)
json.dump(rep, open(f'seed_q1_W4hop_L{L}_R{R}.json', 'w'), indent=1, default=str)
