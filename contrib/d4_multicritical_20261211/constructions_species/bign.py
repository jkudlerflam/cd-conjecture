import sys, json, numpy as np
from species import inchworm
from fb import basis
R = json.load(open(sys.argv[1]))['results']; R.sort(key=lambda r: -r['J'])
p = np.array(R[int(sys.argv[2])]['p']); h = inchworm(p); L = int(sys.argv[3])
E1 = min(basis(L, 1).levels(h, k, 1)[0] for k in range(L))
for n in range(1, int(sys.argv[4]) + 1):
    B = basis(L, n)
    Es = [B.levels(h, k, 1)[0] for k in (0, L // 2)]
    print(n, 'e(0)-e1=%.4f e(pi)-e1=%.4f' % (Es[0] / n - E1, Es[1] / n - E1), flush=True)
