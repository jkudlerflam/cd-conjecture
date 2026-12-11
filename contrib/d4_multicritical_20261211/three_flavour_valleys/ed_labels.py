"""Ring ED (rot frame, L = 8): ground-state flavour-label correlations.  p_same = probability that two consecutive
particles (in cyclic order) carry the same flavour, averaged over the ground manifold; 1/3 for uncorrelated labels,
1 for flavour-ferromagnetic, < 1/3 for antiferro (SU(3)-singlet-like).  python ed_labels.py L J1,J2,.. hz1,hz2,.."""
import sys, numpy as np, scipy.sparse.linalg as sla, itertools
from tfv import bond, rot, ring_H
L = int(sys.argv[1]); Js = [float(x) for x in sys.argv[2].split(',')]; hzs = [float(x) for x in sys.argv[3].split(',')]
dl = float(sys.argv[4]) if len(sys.argv) > 4 else 3 / 16
cfgs = np.array(list(itertools.product(range(4), repeat=L)))  # site 0 most significant (matches ring_H kron order)
ps = np.zeros(len(cfgs)); pn = np.zeros(len(cfgs)); npart = np.zeros(len(cfgs))
for i, c in enumerate(cfgs):
    lab = [x for x in c if x]
    npart[i] = len(lab)
    if len(lab) >= 2:
        pn[i] = len(lab); ps[i] = sum(lab[k] == lab[(k + 1) % len(lab)] for k in range(len(lab)))
for J in Js:
    for hz in hzs:
        h = bond(dl, hz, J=J)
        H = ring_H([rot(h, 0), rot(h, 1)], 4, L)
        w, V = sla.eigsh(H, k=6, which='SA'); o = np.argsort(w); w = w[o]; V = V[:, o]
        g = np.sum(w < w[0] + 1e-8)
        P = np.sum(np.abs(V[:, :g]) ** 2, axis=1) / g
        print(f'J={J} hz={hz}: E0/L={w[0]/L:.5f} deg={g} gaps={np.round(w[1:4]-w[0],4)} <N>={P@npart:.3f} p_same={(P@ps)/max(P@pn,1e-12):.3f}', flush=True)
