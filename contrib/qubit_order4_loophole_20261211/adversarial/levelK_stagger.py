"""Level-K (operator on P2, before eliminating the penalised gaps) order-5 creation and order-6 one-body
hops by 3 and 4, at uniform q=1, q=3 and at the period-2 enlarging locus (p_e=-1, p_o=3)."""
import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from adv_core import pipeline
L = 16
for pe, po in ((1, 1), (3, 3), (-1, 3)):
    J2 = [dict(p=(pe if j % 2 == 0 else po)) for j in range(L)]
    info = pipeline(L, [dict(v=1.), dict(a=1., b=-1.), J2], P=2, upto=6)
    st = list(map(int, info['P2'])); idx = {x: i for i, x in enumerate(st)}
    K = info['levelK']; K5 = K[3]; K6 = K[4]
    print(f'p_e={pe} p_o={po}')
    for x0 in (0, 1):
        for g in (3, 4):
            a = idx[1 << x0]; b = idx[1 << (x0+g)]; pr = idx[(1 << x0) | (1 << (x0+g))]
            print(f'  x={x0} g={g}: K4 pair diag {K[2][pr,pr].real:9.4f}  K5 {{x}}->{{x,x+g}} {K5[pr,a]:.4f}  '
                  f'K5 {{x+g}}->{{x,x+g}} {K5[pr,b]:.4f}  level-K K6 hop x->x+g {K6[b,a]:.4f}')
