"""OBC entanglement fitter, same as ../../signs_r4/hierarchy/common.obc_c (copied; calibrated there to read
0.963-0.977 on free fermions, L = 48-96, i.e. ~3% low)."""
import numpy as np
def obc_c(S, L, lo=None, w=4):
    S = np.asarray(S); l = np.arange(1, L)
    lo = lo or max(2, L // 8)
    Ss = np.convolve(S, np.ones(w) / w, mode='same')
    x = np.log(2 * L / np.pi * np.sin(np.pi * l / L))
    sel = (l >= lo + w) & (l <= L - lo - w)
    p = np.polyfit(x[sel], Ss[sel], 1)
    return 6 * p[0]
