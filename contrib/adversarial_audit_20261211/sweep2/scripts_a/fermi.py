import sys; sys.dont_write_bytecode=True
import numpy as np
name, N = sys.argv[1], int(sys.argv[2])
E = np.load(f"E_{name}_N{N}.npy"); k = 2*np.pi*np.arange(N)/N
dk = 2*np.pi/N
for b in range(E.shape[1]):
    e = E[:, b]; s = np.sign(e); idx = np.nonzero(s != np.roll(s, -1))[0]
    print("level", b, "max|E|=%.3e" % np.abs(e).max(), "zero crossings:", len(idx))
    for i in idx:
        j = (i+1) % N
        v = (e[j]-e[i])/dk
        kk = k[i] + dk*(-e[i])/(e[j]-e[i]); kk = kk - 2*np.pi if kk > np.pi else kk
        print("   k=%.6f v=%.4e" % (kk, v))
