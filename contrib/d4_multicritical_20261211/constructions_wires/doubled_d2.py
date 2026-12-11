"""Two decoupled legs of the d = 2 c ~ 2 candidate (contrib/d2_xy_yx_chirality_imps_20261118) as a d = 4 NN bond.
h4 = h2 (x) 1 on leg A + h2 on leg B (site = qubit A (x) qubit B), h2 = a XY + b YX + ZZ - (h/2)(Z(x)1 + 1(x)Z).
python doubled_d2.py check            -> verifies the 16x16 bond literal form and Hermiticity
python doubled_d2.py fes chi1 chi2 .. -> iDMRG FES of the single leg (d = 2), c_leg; c(d=4) = 2 c_leg exactly."""
import sys, json, time
from common import *
X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1]).astype(complex); I2 = np.eye(2)

def h2(delta=3 / 16, hz=1.783):
    a, b = (1 + delta) / 2, (1 - delta) / 2
    return a * np.kron(X, Y) + b * np.kron(Y, X) + np.kron(Z, Z) - hz / 2 * (np.kron(Z, I2) + np.kron(I2, Z))

def h4(delta=3 / 16, hz=1.783):
    sys.path.insert(0, TOOLS)
    from models import ladder_bond
    hh = h2(delta, hz)
    return ladder_bond(hh, hh)

if __name__ == '__main__':
    if sys.argv[1] == 'check':
        H = h4(); print('hermitian', np.allclose(H, H.conj().T), 'nnz', np.count_nonzero(np.abs(H) > 1e-12))
        # spectrum additivity check on a 3-site open chain
        from functools import reduce
        def chain(hb, d, L):
            Ht = 0
            for j in range(L - 1):
                Ht = Ht + np.kron(np.kron(np.eye(d ** j), hb), np.eye(d ** (L - j - 2)))
            return Ht
        e4 = np.linalg.eigvalsh(chain(H, 4, 3))[:4]; e2 = np.linalg.eigvalsh(chain(h2(), 2, 3))
        print('E0(d=4,L=3) =', e4[0], ' 2*E0(d=2,L=3) =', 2 * e2[0])
    else:
        from dmrg import idmrg_scan, fit_fes
        chis = [int(x) for x in sys.argv[2:]]
        rows, psi = idmrg_scan(h2().astype(complex), 2, chis, cell=4, verbose=True)
        c, sl = fit_fes(rows, last=3)
        print(json.dumps(dict(rows=[{k: v for k, v in r.items() if k != 'S'} for r in rows], c_leg=c, slopes=sl, c_d4=2 * c)))
