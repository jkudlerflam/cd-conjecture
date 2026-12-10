"""Larger literal checks: d=8 range-14 design on L=18 (N=3); d=3 range-9 design on L=20 (N=5, L>=2r-1);
d=2 range-7 design on L=18 (N=6).  Writes check_large.json."""
import numpy as np, json, sys
from table_gate import TableGate
from gated import general_gate
import check_table, check_gated
rng = np.random.default_rng(7)
def rand_h(d):
    A = rng.normal(size=(d*d, d*d)) + 1j*rng.normal(size=(d*d, d*d)); return (A + A.conj().T)/2
out = []
g2 = general_gate(3, [0, 1], (0,), -1, 6, [0b01, 0b11])
out.append(check_gated.check('random complex d=2, r=7, L=18', g2, rand_h(2), 18, 0.3))
g3 = general_gate(4, [0, 1, 2], (0,), -1, 8, [0b001, 0b011, 0b111])
out.append(check_gated.check('random complex d=3, r=9, L=20', g3, rand_h(3), 20, 0.3))
W8 = [int(w, 2) for w in ['010000', '011000', '010100', '011100', '010110', '011010', '011110', '010111']]
out.append(check_table.check('random complex d=8, r=14, L=18', TableGate(W8, 6, 0, 2), rand_h(8), 18, 0.3))
json.dump(out, open('check_large.json', 'w'), indent=1)
print('ALL PASS' if all(r['pass'] for r in out) else 'FAILURE')
