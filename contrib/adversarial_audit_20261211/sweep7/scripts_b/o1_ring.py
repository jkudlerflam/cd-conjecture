import numpy as np, itertools, sys
sys.path.insert(0, '/tmp/audit/sweep7/b')
from o1_sign import bond_tJ, bond_ULS, sign_free
from scipy.sparse import lil_matrix, csr_matrix
def build_ring(h, d, L, states):
    index = {s: i for i, s in enumerate(states)}
    H = lil_matrix((len(states),)*2)
    nz = [(r, c, h[r, c]) for r in range(d*d) for c in range(d*d) if abs(h[r, c]) > 1e-14]
    for k, s in enumerate(states):
        for j in range(L):
            j2 = (j+1) % L; col = s[j]*d + s[j2]
            for r, c, v in nz:
                if c != col: continue
                t = list(s); t[j], t[j2] = divmod(r, d); H[index[tuple(t)], k] += v
    return csr_matrix(H)
for name, h, d, L, labels, conts in [("SU(3) tJ", bond_tJ(3), 4, 6, [1,2,3], [(3,0,0),(2,1,0),(1,1,1)]),
                                       ("SU(4) ULS", bond_ULS(4), 4, 6, [0,1,2,3], [(3,1,1,1),(2,2,1,1)]),
                                       ("SU(4) ULS", bond_ULS(4), 4, 7, [0,1,2,3], [(4,1,1,1),(2,2,2,1)])]:
    for cont in conts:
        st = [s for s in itertools.product(range(d), repeat=L) if all(s.count(l) == c for l, c in zip(labels, cont)) and sum(x in labels for x in s) == sum(cont)]
        H = build_ring(h, d, L, st); ok, _ = sign_free(H)
        print(name, "ring L=%d" % L, cont, "sign-free:", ok, "E0=%.5f" % np.linalg.eigvalsh(H.toarray())[0])
