"""Independent check of K4|P2 = c3 D3 + c4 D4 at random complex translation-invariant jets."""
import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from adv_core import pipeline, gaps_of

rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 7)
L = int(sys.argv[1]) if len(sys.argv) > 1 else 10
cz = lambda s=1.: s*(rng.normal()+1j*rng.normal())


def rand_bond(s):
    return dict(v=s*rng.normal(), u=s*rng.normal(), t=cz(s), p=cz(s), f=cz(s), a=cz(s), b=cz(s))


def formula(a1, b1, p2):
    X3 = p2 - (a1**2 - a1*b1 + b1**2); X4 = p2 - (a1**2 + b1**2)/2
    return 2/3*abs(X3)**2, abs(X4)**2, X3, X4


def analyse(info, L):
    K4 = info['K4']; st = info['P2']
    D3 = np.array([sum(g == 3 for g in gaps_of(x, L)) for x in st])
    D4 = np.array([sum(g == 4 for g in gaps_of(x, L)) for x in st])
    d = np.real(np.diag(K4))
    A = np.vstack([D3, D4]).T
    c, *_ = np.linalg.lstsq(A, d, rcond=None)
    res = np.abs(K4 - np.diag(A @ c)).max()
    off = np.abs(K4 - np.diag(np.diag(K4))).max()
    return c, res, off


if __name__ == '__main__':
    print('L', L)
    trials = []
    for trial in range(int(sys.argv[3]) if len(sys.argv) > 3 else 4):
        if trial == 0:
            a1, b1, p2 = 1., -1., 1.
        else:
            a1, b1, p2 = cz(), cz(), cz(2)
        J = [dict(v=1.), dict(a=a1, b=b1, v=rng.normal()),
             dict(p=p2, v=rng.normal(), a=cz(.5), b=cz(.5)),
             rand_bond(.5), rand_bond(.5)]
        info = pipeline(L, J, P=1, upto=4)
        c, res, off = analyse(info, L)
        f3, f4, X3, X4 = formula(a1, b1, p2)
        print(f'trial {trial}: a1={a1:.3f} b1={b1:.3f} p2={p2:.3f}  dimP2={len(info["P2"])}')
        print(f'  order1|P={info["order1_on_P"]:.1e} ct2res={info["ct2_res"]:.1e} min eig ord2={info["order2_min_eig"]:.2e} '
              f'ord3|P2 after ct={info["order3_on_P2"]:.1e}')
        print(f'  c3 fit={c[0]:.12f} formula={f3:.12f}  c4 fit={c[1]:.12f} formula={f4:.12f}')
        print(f'  matrix residual={res:.1e} offdiag={off:.1e}  X3-X4={X3-X4:.6f}  -(a1-b1)^2/2={-(a1-b1)**2/2:.6f}')
