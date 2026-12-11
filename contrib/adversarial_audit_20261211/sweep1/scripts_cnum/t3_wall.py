import sys, numpy as np, mpmath as mp
sys.path.insert(0, "/home/user/cd-conjecture/contrib/c_numerics_20261211/effective_d8")
from members import wall
from bands import mp_member, h_of_k
m = wall(2); mp.mp.dps = 40
T, M = mp_member(m)
print("T/|T00| =", T); print("M =", M)
Tf = np.array(T.tolist(), dtype=float); Mf = np.array(M.tolist(), dtype=complex)
print("T float", Tf, "u", complex(Mf[0,0]))
ks = np.linspace(-np.pi, np.pi, 20001)
E = []
for k in ks[::50]:
    E.append([float(e) for e in mp.eighe(h_of_k(T, M, mp.mpf(k)))[0]])
E = np.array(E); print("band ranges", E.min(0), E.max(0))
np.save("/tmp/audit/cnum/wall2_E.npy", E)
