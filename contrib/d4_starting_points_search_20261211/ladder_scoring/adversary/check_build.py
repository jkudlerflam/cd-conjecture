"""Cross-check own ladk.py (k=0) against the model definition effmodel_contacts.build (read-only import)."""
import sys, numpy as np
sys.path.insert(0, '/home/user/cd-conjecture/contrib/d4_nn_unbounded_20261211/ladders_r2/mixing')
import effmodel_contacts as EC
from scipy.sparse.linalg import eigsh
from ladk import Sector, T
for L, cont in [(18, (0, 1, 1)), (18, (0, 2, 2)), (24, (0, 2, 2)), (24, (0, 1, 3)), (21, (0, 2, 3))]:
    pars = dict(tau=T, W=10 * T, Vp=-2.2 * T, Vm=-2.2 * T, X=-2 * T)
    B, H = EC.build(L, 3, cont, pars)
    e = np.sort(eigsh(H, k=1, which='SA', tol=1e-12)[0])[0] / T
    S = Sector(L, cont)
    print(L, cont, 'full dim', len(B), 'E0(def) %.9f' % e, ' own k=0 %.9f' % S.levels(1)[0])
