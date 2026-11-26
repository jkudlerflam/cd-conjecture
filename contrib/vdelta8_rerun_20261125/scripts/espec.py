"""Mid-chain entanglement spectrum of a stored right-canonical Z2 MPS (z2dmrg format), by block QR from the left to the centre.
Reports the lowest levels of -ln p in each parity block, and the 'doublet' measure: for the leading 12 levels, the median
relative gap between consecutive levels (a cat of two T-partner states makes near-degenerate pairs).  usage: python espec.py ckpt.npz"""
import sys, numpy as np
sys.path.insert(0, '.')
import z2dmrg as Z
for fn in sys.argv[1:]:
    psi = Z.MPS.load(fn); L = psi.L
    for j in range(L // 2):
        Z._qr_move_right(psi, j)
    C = psi.M[L // 2]
    D = psi.dims; n0a = psi.n0[L // 2]; n0b = psi.n0[L // 2 + 1]
    # Schmidt values across the left bond of the centre site L/2: SVD of C reshaped (a, s b) blockwise by left label
    ps = {}
    for qa in (0, 1):
        rows = Z.bsl(n0a, D[L // 2], qa)
        blk = np.hstack([C[rows, s, Z.bsl(n0b, D[L // 2 + 1], qa ^ s)] for s in (0, 1)])
        ps[qa] = np.linalg.svd(blk, compute_uv=False) ** 2
    tot = sum(p.sum() for p in ps.values())
    allp = np.sort(np.concatenate([p / tot for p in ps.values()]))[::-1]
    S = -np.sum(allp[allp > 1e-30] * np.log(allp[allp > 1e-30]))
    xi = -np.log(allp[:12])
    print(fn.split('/')[-1], 'L=%d S(L/2)=%.4f' % (L, S))
    for q in (0, 1):
        p = np.sort(ps[q] / tot)[::-1][:6]
        print('   block %d: -ln p =' % q, ' '.join('%.3f' % x for x in -np.log(p)))
    gaps = np.diff(xi); print('   leading 12 levels:', ' '.join('%.3f' % x for x in xi))
