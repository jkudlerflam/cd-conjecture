"""Independent open Fermi sea with two known slopes. All sites are zero based."""
import numpy as np
from speeds import sample, diagnostics


def free_data(L, anchors, a, b):
    # H=2(C-cos(a))(C-cos(b)), C=half adjacency.
    k = np.pi*np.arange(1, L+1)/(L+1)
    occ = k[(k > a) & (k < b)]
    rows = np.sqrt(2/(L+1))*np.sin(np.outer(np.arange(1, L+1), occ))
    # The four open operators are strictly interior. The derivative adds two sites.
    C = np.diag(np.ones(6)/2, 1)
    C = C+C.T
    H = 2*(C-np.cos(a)*np.eye(7)) @ (C-np.cos(b)*np.eye(7))

    def hop(j, d, factor):
        z = np.zeros((7, 7), complex)
        z[3+j, 3+j+d] = factor
        return z+z.conj().T
    ops = [hop(0, 0, .5), sum(hop(j, 1, .25) for j in [-1, 0]),
           sum(hop(j, 1, -.25j) for j in [-1, 0]), hop(-1, 2, -.5j)]
    ops = np.array(ops)
    ops = np.concatenate((ops, 1j*(H@ops-ops@H)))
    c = np.zeros((len(anchors), L, 8, 8))
    for m, i in enumerate(anchors):
        P = rows[i-3:i+4] @ rows.T
        j = np.arange(i+7, L-3)
        G = P[:, j[:, None]+np.arange(-3, 4)].transpose(1, 0, 2)
        val = -np.einsum('raij,bji->rab',
                         G.transpose(0, 2, 1)[:, None]@ops@G[:, None], ops)
        assert np.max(abs(val.imag)) < 1e-14
        c[m, j] = val.real
    return c


def main():
    a, b = np.pi*np.array([.149, .61])
    v = np.sort(2*np.sin([a, b])*(np.cos(a)-np.cos(b)))
    print("Exact magnitudes", v)
    print("   L    x    r   w     positive B         positive T     station  closure  defect")
    for L in (128, 256, 512, 1024):
        for x in (L//4, 3*L//8):
            i = np.arange(x, x+4)
            c = free_data(L, i, a, b)
            for r, w in [(36, 9), (9*L//32, L//16+1)][:1+(L > 128)]:
                d = diagnostics(sample(c, i, r, w))
                p = np.sort(d['T'])
                assert np.isreal(p).all()
                print(f"{L:4} {x:4} {r:4} {w:3} ", end='')
                print(' '.join(f"{u:8.5f}" for u in [*d['B'][2:], *p[2:].real]),
                      *(f"{d[k]:8.1e}" for k in ['station', 'closure', 'defect']))
                points = np.array([a, -a, b, -b])
                f = np.array([np.ones(4), np.cos(points), np.sin(points), np.sin(2*points)])
                speeds = -2*(2*np.cos(points)-np.cos(a)-np.cos(b))*np.sin(points)
                R = np.linalg.solve(f.T, speeds[:, None]*f.T)
                _, corr, deriv, second = sample(c, i, r, w)
                T = np.linalg.solve(deriv[:4, :4], -corr[:4, 4:])
                S = np.linalg.solve(second[:4, :4], -corr[4:, 4:])
                assert np.linalg.norm(T-R) < 20/r and np.linalg.norm(S-R@R) < 50/r
                assert d['station'] < 1e-7
                assert max(abs(p[2:]-v)) < 10/r


if __name__ == '__main__':
    main()
