"""Free logical band on the open chain of N cells (no boundary kernels), half filling:
entanglement at cell boundaries and Calabrese-Cardy fits.  Same fit applied to a
calibration control (nearest-neighbour tight binding with F independent copies is trivial;
we use the band itself and a uniform c=1 chain of the same number of cells)."""
import sys, json
import numpy as np
from band import transfer, open_chain_h, free_entropies

def cc_fit(S_cells, N, skip=1):
    """S(l) = c/6 log[(2N/pi) sin(pi l/N)] + const, l = cell boundary index 1..N-1, fit on skip..N-skip."""
    l = np.arange(1, N)
    x = np.log(2*N/np.pi*np.sin(np.pi*l/N))
    sel = (l >= skip) & (l <= N-skip)
    A = np.vstack([x[sel]/6, np.ones(sel.sum())]).T
    c, b = np.linalg.lstsq(A, S_cells[sel], rcond=None)[0]
    return float(c)

def doubling(S_mid_N, S_mid_2N):
    """c from S(N/2) at N and 2N: dS = c/6 log 2."""
    return 6*(S_mid_2N - S_mid_N)/np.log(2)

def cell_entropies(T, N):
    n = T.shape[0]
    H = open_chain_h(T, N)
    e = np.linalg.eigvalsh(H)
    S, _ = free_entropies(H)
    return S[n-1::n][:N-1], e   # cuts between cells

if __name__ == "__main__":
    out = {}
    for n, ctl in ((2, dict(a=0.75, D=2.0, w=0.3)), (3, dict(a=1.0, D=2.0, w=0.45, termination=1.0))):
        T = transfer(n, ctl["D"], ctl["a"], ctl["w"], ctl.get("termination", 0.0))
        T = T/np.abs(T).max()
        rows = {}
        for N in (4, 8, 16, 32, 64, 128, 256):
            S, e = cell_entropies(T, N)
            rows[N] = dict(S=S.tolist(), Smid=float(S[N//2-1]), c_cc=cc_fit(S, N, max(1, N//8)),
                           nneg=int((e < 0).sum()), gapfrac=float(np.min(np.abs(e))))
        Ns = sorted(rows)
        for a_, b_ in zip(Ns[:-1], Ns[1:]):
            rows[b_]["c_doubling"] = doubling(rows[a_]["Smid"], rows[b_]["Smid"])
        out[n] = dict(ctl=ctl, rows=rows)
        for N in Ns:
            r = rows[N]
            print(n, N, "Smid=%.4f cCC=%.3f cdbl=%s" % (r["Smid"], r["c_cc"], "%.3f" % r["c_doubling"] if "c_doubling" in r else "-"))
    # calibration: uniform tight-binding chain with N sites (c=1)
    for N in (8, 16, 32, 64):
        H = -np.eye(N, k=1) - np.eye(N, k=-1)
        S, _ = free_entropies(H, nf=N//2)
        print("TB c=1 N=%d cCC=%.3f" % (N, cc_fit(S, N, max(1, N//8))))
    json.dump(out, open("free_reference.json", "w"), indent=1)
