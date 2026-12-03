"""Finite-Db bulk blocks of the order lambda^2 g^2 one-body Hamiltonian.

For a hard-walled open segment of K cells (every walker explicit, all walks, hand-offs,
wall motion, ports on every internal W W pair), compute the one-body matrix eps on all
K n bits and the order-g^0 energies, then store the blocks
    M  = eps[c, c],  T_r = eps[c, c + r]   (c the middle cell, (K-1)//2)
and, for comparison with the leading coefficient, Db^2 times them.
Usage: python3 finite_blocks.py n K Db [Db ...]
"""
import json, os, sys, time
import numpy as np
from wallseg import Segment

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    n, K = int(sys.argv[1]), int(sys.argv[2])
    dbs = [float(x) for x in sys.argv[3:]]
    t0 = time.time()
    seg = Segment(n, K, "hard", "full")
    print(dict(n=n, K=K, geometries=seg.N, nnz=int(seg.hops.nnz), build_s=round(time.time() - t0, 1)), flush=True)
    for Db in dbs:
        t1 = time.time()
        seg.factor(Db)
        eps, e0 = seg.one_body()
        g0 = seg.g0_energies([frozenset()] + [frozenset([a]) for a in range(seg.nbits)])
        c = (K - 1) // 2
        blk = lambda a, b: eps[a * n:(a + 1) * n, b * n:(b + 1) * n]
        out = dict(n=n, K=K, Db=Db, states=seg.N, margin=seg.margin, vacuum=e0,
                   g0_vacuum=float(g0[0]), g0_one_particle_spread=float(np.ptp(g0[1:])),
                   solver="LU" if seg.N <= seg.lu_max else "PCG",
                   pcg_worst_rel_residual=getattr(seg.lu, "worst", None),
                   source_residual=seg.src_resid,
                   M=blk(c, c).tolist(), T=[blk(c, c + r).tolist() for r in range(1, K - c)],
                   eps=eps.tolist(), seconds=round(time.time() - t1, 1))
        fn = os.path.join(HERE, "data", "blocks_n%d_K%d_Db%g.json" % (n, K, Db))
        json.dump(out, open(fn, "w"))
        print({k: out[k] for k in ("Db", "margin", "vacuum", "g0_one_particle_spread", "solver",
                                     "pcg_worst_rel_residual", "seconds")}, flush=True)


if __name__ == "__main__":
    main()
