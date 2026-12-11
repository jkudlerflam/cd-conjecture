"""Scan carrier controls (a, D, w) for the leading-band Fermi-pair count and velocity spread."""
import sys
import numpy as np
from band import transfer, carrier

def stats(T, nk=2048):
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False) + 1e-3
    Hk = np.exp(1j*ks)[:, None, None]*T + np.exp(-1j*ks)[:, None, None]*T.T
    ev = np.linalg.eigvalsh(Hk)
    dk = ks[1]-ks[0]
    vs = []
    for b in range(T.shape[0]):
        s = ev[:, b]
        idx = np.nonzero(np.sign(s) != np.sign(np.roll(s, -1)))[0]
        for i in idx:
            vs.append(abs(np.roll(s, -1)[i]-s[i])/dk)
    return len(vs), (min(vs) if vs else 0.0), np.abs(ev).max()

if __name__ == "__main__":
    n = int(sys.argv[1])
    rows = []
    for a in (1.5, 2., 3., 4.):
        for D in (0., 0.5, 1., 2., 4.):
            for w in (0.125, 0.25, 0.5, 0.75, 1.0, 1.5):
                h = carrier(n+2, D, a, w)
                gap = np.linalg.eigvalsh(h).min()
                if gap < 0.5:
                    continue
                T = transfer(n, D, a, w)
                cnt, vmin, bw = stats(T)
                rows.append((cnt//2, vmin/bw, a, D, w, gap, bw))
    rows.sort(key=lambda r: (-r[0], -r[1]))
    for r in rows[:25]:
        print("F=%d vmin/bw=%.2e a=%g D=%g w=%g headgap=%.2f bw=%.2e" % r)
