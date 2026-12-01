import numpy as np, sys
from tcore import T_literal
np.set_printoptions(linewidth=200, precision=3)
def nplus_grid(T, M, ks):
    out = []
    for k in ks:
        Hk = M + np.exp(1j*k)*T + np.exp(-1j*k)*T.conj().T
        out.append(int((np.linalg.eigvalsh(Hk) > 0).sum()))
    return np.array(out)
for n in [6, 10, 16, 24]:
    gap = 2*(np.cos(np.pi/(n+2)) - np.cos(2*np.pi/(n+2)))
    for delta in [0.03, 0.3, 1, 3, 10, 30]:
        Delta = delta*gap
        a = 2*np.cos(np.pi/(n+2)) + Delta
        T = T_literal(n, a); T = T/np.abs(T).max()
        S = (T+T.T)/2; A = (T-T.T)/2
        sv = np.linalg.svd(T, compute_uv=False)
        es = np.linalg.eigvalsh(S)
        ks = np.linspace(0, np.pi, 1501)
        best = (0, None)
        for mu in np.concatenate([[0.0], np.logspace(-8, 0.5, 60), -np.logspace(-8, 0.5, 60)]):
            N = nplus_grid(T, mu*np.eye(n), ks)
            cnt = 2*int(np.abs(np.diff(N)).sum())
            if cnt > best[0]: best = (cnt, mu)
        print(f"n={n} delta={delta:5} Delta={Delta:.4f} | sig(S)=({(es>0).sum()},{(es<0).sum()}) |A|/|S|={np.linalg.norm(A,2)/np.linalg.norm(S,2):.3f} sv[:6]/sv0={sv[:6]/sv[0]} | max FP over mu = {best}")
    sys.stdout.flush()
