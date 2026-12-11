"""ED check of construction's general-(a1,b1) formula at q=1:
 c3 = (2/3)|p2-(a1^2-a1 b1+b1^2)|^2 / s, c4 = |p2-(a1^2+b1^2)/2|^2 / s ?  We report raw c3, c4 and the
 order-2 scale lam (gap-2 penalty relative to default) so the normalisation can be compared."""
import numpy as np, json, time
from ed import *; from coef import taylor; from common import *
L = 12; mom = Momentum(L); out = []
inP = lambda s: blockade(s, L)
inP2 = lambda s: blockade(s, L) and in_P4(s, L, 1, tuned=True)
CT = [('u', 1.), ('t', 1.), ('t', 1j), ('f', 1.), ('f', 1j), ('s', 1.)]
def ctops(confs):
    return [L*np.eye(len(confs)) if key == 's' else full_H(L, {1: {key: val}}, 1.0)[confs][:, confs].toarray()
            for key, val in CT]
def fitct(target, confs, extra_ops=()):
    ops = ctops(confs) + list(extra_ops)
    Am = np.array([o.ravel() for o in ops]).T; bm = target.ravel()
    c, *_ = np.linalg.lstsq(np.vstack([Am.real, Am.imag]), np.concatenate([bm.real, bm.imag]), rcond=None)
    ct = {}
    for (key, val), x in zip(CT, c[:len(CT)]):
        ct[key] = ct.get(key, 0) - x*val
    return ct, c[len(CT):], abs(Am @ c - bm).max()
confs0, C0, *_ = taylor(mom, jets_default(1), inP, emax=0.05, deg=9)
for a1, b1, p2 in [(1.3, -0.6, 1.0), (1.3, -0.6, 2.2), (0.8+0.3j, -1.1, 1.5-0.4j)]:
    t0 = time.time()
    J = jets_default(1); J[1] = dict(a=a1, b=b1); J[2]['p'] = p2
    confs, C, *_ = taylor(mom, J, inP, emax=0.05, deg=9)
    assert (confs == confs0).all()
    ct2, lam, r2 = fitct(C[2], confs, [C0[2]])
    J = add(J, {2: ct2})
    confs, C, *_ = taylor(mom, J, inP2, emax=0.08)
    ct3, _, r3 = fitct(C[3], confs)
    J = add(J, {3: ct3})
    confs, C, *_ = taylor(mom, J, inP2, emax=0.08)
    idx = {int(cc): i for i, cc in enumerate(confs)}
    d = lambda g: C[4][idx[1 | (1 << g)], idx[1 | (1 << g)]].real
    lam = float(np.real(lam[0]))
    r = dict(a1=str(a1), b1=str(b1), p2=str(p2), order2_scale=lam, order2_fit_resid=float(r2), order3_fit_resid=float(r3),
             c3=d(3)-d(6), c4=d(4)-d(6), c5=d(5)-d(6),
             formula_c3=2/3*abs(p2-(a1**2-a1*b1+b1**2))**2, formula_c4=abs(p2-(a1**2+b1**2)/2)**2,
             secs=time.time()-t0)
    r['ratio_c3'] = r['c3']/r['formula_c3']; r['ratio_c4'] = r['c4']/r['formula_c4']
    print(r, flush=True); out.append(r)
json.dump(out, open('penalty_general_L12.json', 'w'), indent=1, default=str)
