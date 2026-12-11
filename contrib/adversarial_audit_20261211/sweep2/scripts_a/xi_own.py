import sys; sys.dont_write_bytecode=True
import numpy as np
name, N = sys.argv[1], int(sys.argv[2])
P = np.load(f"P_{name}_N{N}.npy"); E = np.load(f"E_{name}_N{N}.npy")
k = 2*np.pi*np.arange(N)/N; k[k > np.pi] -= 2*np.pi
dk = 2*np.pi/N
# finite-difference projector derivative
dP = np.linalg.norm(np.roll(P, -1, 0)-P, axis=(1, 2))/dk
rank = (E < 0).sum(1); jump = rank != np.roll(rank, -1)
dP[jump] = 0  # Fermi points
order = np.argsort(dP)[::-1]
used = []
print("top dP/dk (FD, Fermi-point steps removed); xi_theirs = ||dP||_F/sqrt2 /sqrt2? we print ||dP||_F/2")
for i in order:
    if any(abs(i-j) < 50 for j in used): continue
    used.append(i)
    # gap across zero
    Eo = E[i][E[i] < 0].max() if (E[i] < 0).any() else np.nan
    Ee = E[i][E[i] > 0].min() if (E[i] > 0).any() else np.nan
    print("k=%.6f  ||dP||_F=%.4g  ||dP||/2=%.4g  gap=%.3e" % (k[i], dP[i], dP[i]/2, Ee-Eo))
    if len(used) == 10: break
# all local minima of the zero-crossing gap below 1e-2 x scale
g = np.where((E < 0).any(1) & (E > 0).any(1), np.min(np.where(E > 0, E, np.inf), 1)-np.max(np.where(E < 0, E, -np.inf), 1), np.inf)
lm = (g < np.roll(g, 1)) & (g < np.roll(g, -1)) & (~jump) & (~np.roll(jump, 1))
print("gap local minima (excluding Fermi points):")
for i in np.nonzero(lm)[0]:
    print("  k=%.6f gap=%.3e levels=%s" % (k[i], g[i], np.array2string(E[i], precision=3)))
