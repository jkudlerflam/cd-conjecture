"""Changing H0: staggered blockade strengths lambda_e != lambda_o (H0 = sum_j lambda_j n_j n_{j+1}).
Reviewer's prediction: the zero sets are those of the bond-resolved formula in rescaled amplitudes
a'=a/lambda, b'=b/lambda, p'=p/lambda.  Test: random lambda_o, random period-2 a,b; choose p on the
rescaled locus X3(even)=X4=0 and check the K4 diagonal of those pairs vanishes; also random p (generic)."""
import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from adv_core import pipeline
rng = np.random.default_rng(5); L = 12
cz = lambda: rng.normal()+1j*rng.normal()
for trial in range(3):
    lam = [1., 0.5+2*rng.random()]
    a = [cz(), cz()]; b = [cz(), cz()]
    ae, ao = a[0]/lam[0], a[1]/lam[1]; be, bo = b[0]/lam[0], b[1]/lam[1]
    pe_r = ae*be; po_r = ae*ao - ae*be + be*bo           # rescaled locus
    p = [pe_r*lam[0], po_r*lam[1]]
    J0 = [dict(v=lam[j % 2]) for j in range(L)]
    J1 = [dict(a=a[j % 2], b=b[j % 2]) for j in range(L)]
    J2 = [dict(p=p[j % 2]) for j in range(L)]
    info = pipeline(L, [J0, J1, J2], P=2, upto=4)
    st = list(map(int, info['P2'])); idx = {x: i for i, x in enumerate(st)}; K4 = info['K4']
    d = {(x, g): K4[idx[(1 << x) | (1 << (x+g))]]*1 for x in (0, 1) for g in (3, 4)}
    d = {k: float(K4[idx[(1 << k[0]) | (1 << (k[0]+k[1]))], idx[(1 << k[0]) | (1 << (k[0]+k[1]))]].real) for k in d}
    pred_odd = abs((ao-be)*(ae-bo))
    print(f'lambda_o={lam[1]:.3f}: K4 pair diag (left parity, gap): {{(0,3):{d[(0,3)]:.2e}, (0,4):{d[(0,4)]:.2e}, '
          f'(1,4):{d[(1,4)]:.2e}, (1,3):{d[(1,3)]:.4f}}}  |X3(odd)| rescaled = {pred_odd:.4f}  ord3|P2={info["order3_on_P2"]:.1e}')
