import sys; sys.dont_write_bytecode=True
import numpy as np, json, time
from scipy.linalg import eigvalsh
name, N = sys.argv[1], int(sys.argv[2]); ls = [int(x) for x in sys.argv[3].split(",")]
P = np.load(f"P_{name}_N{N}.npy"); n = P.shape[1]
Cr = np.fft.ifft(P, axis=0)  # Cr[r] = (1/N) sum_k e^{ikr} P(k)
print("max imag", np.abs(Cr.imag).max())
Cr = Cr.real
out = {}
for l in ls:
    t=time.time()
    idx = np.arange(l); R = (idx[:, None]-idx[None, :]) % N
    C = Cr[R].transpose(0, 2, 1, 3).reshape(l*n, l*n); C = 0.5*(C+C.T)
    w = eigvalsh(C, overwrite_a=True, check_finite=False); w = w[(w > 1e-15) & (w < 1-1e-15)]
    out[l] = float(-np.sum(w*np.log(w)+(1-w)*np.log(1-w)))
    print(l, out[l], round(time.time()-t,1), flush=True)
json.dump(out, open(f"S_{name}_N{N}.json", "w"))
ch = lambda l: np.log(N/np.pi*np.sin(np.pi*l/N))
L = sorted(out)
for a, b in zip(L, L[1:]):
    print("c_loc(%d-%d) = %.4f" % (a, b, 3*(out[b]-out[a])/(ch(b)-ch(a))))
