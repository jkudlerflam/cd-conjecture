"""Cross-check frame.check against the 2026-12-10 TableGate checker on random codes with D = all positions
(window = k1 bits before, two full words, k2 bits after).  Prints number of disagreements."""
import sys, random
sys.path.insert(0, '../../qubit_range3_20261210/compiler')
from table_gate import TableGate
from frame import Frame, check
random.seed(1); bad = 0; n = 0; stats = {}
for trial in range(400):
    l = random.choice([3, 4, 5]); d = random.choice([2, 3, 4]); k1 = random.randint(0, 2); k2 = random.randint(0, 2)
    W = random.sample(range(2 ** l), d)
    tg = TableGate(W, l, k1, k2).check()
    fr = Frame(l, tuple(range(l)), (), -k1, 2 * l + k2); c = check(fr, W)
    a = (tg['CONS'], tg['EXCL'], tg['FIELD'], tg['G'] >= 2 * l)
    b = (c['CONS'], c['EXCL'], c['FIELD'], c['SPACING'])
    n += 1; bad += a != b; stats[a] = stats.get(a, 0) + 1
    if a != b: print('DISAGREE', l, W, k1, k2, a, b)
print('trials', n, 'disagreements', bad, stats)
