"""Compare lb_linear.check with independent brute.py on many word sets."""
import sys, random, itertools, time
sys.path.insert(0, '/home/user/cd-conjecture/contrib/qubit_range_shrink_20261211/lowerbound')
from lb_linear import check
sys.path.insert(0, '/tmp/audit/range')
from brute import run

random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
cases = []
# logged maximal sets + one extra word (claimed killed), and logged sets themselves (claimed passing)
cases += [(6, ['0001', '1001', '1101']), (6, ['0001', '1001', '1101', '0101']), (6, ['0010', '0110', '1110', '1010']),
          (7, ['00001', '01001', '10001', '11001']), (7, ['00001', '01001', '10001', '11001', '00101']),
          (7, ['0001', '0011', '0111']), (7, ['0001', '0011', '0111', '1111']),
          (6, ['001', '011']), (6, ['001', '011', '101'])]
for _ in range(25):
    r = random.choice([5, 6, 7]); l = random.choice([3, 4, 5]); d = random.choice([2, 3, 4])
    if l >= r: continue
    W = random.sample([''.join(x) for x in itertools.product('01', repeat=l)], d)
    cases.append((r, W))
for r, W in cases:
    Wt = [tuple(int(c) for c in w) for w in W]; l = len(W[0])
    N = max(5, -(-2 * r // l) + 3)
    if len(W) ** N * l > 60000: N = max(4, -(-2 * r // l) + 1)
    t = time.time()
    c = check(Wt, r); b = run(Wt, r, N, 'gen'); br = run(Wt, r, N, 'real')
    flag = '' if (c is None) == b['feasible'] else '  <-- MISMATCH'
    flag2 = '' if b['feasible'] == br['feasible'] else '  <-- REAL-SYM DIFFERS'
    print(r, W, 'N=%d' % N, 'lb_linear:', 'pass' if c is None else 'fail', 'brute(gen):', b['feasible'],
          'brute(real):', br['feasible'], flag, flag2, round(time.time() - t, 1), flush=True)
