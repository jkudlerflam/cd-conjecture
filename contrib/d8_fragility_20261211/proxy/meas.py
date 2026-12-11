"""Summaries of the iDMRG measurements: CDW amplitude, n(k) jumps at Fermi points, S(q) peaks, pair correlator decay."""
import json, sys
import numpy as np


def nk(G, ks):
    r = np.arange(len(G)); w = np.cos(np.pi*r/(2*len(G)))**2   # smooth window
    return np.array([np.real(G[0] + 2*np.sum((w*G)[1:]*np.exp(1j*k*r[1:]))) for k in ks])


def summary(fn):
    d = json.load(open(fn))
    m = d["meas"]
    G = np.array(m["G_re"]) + 1j*np.array(m["G_im"])
    n = np.array(m["n"]); NN = np.array(m["NN"])
    nbar = n.mean()
    Cn = NN - n[0]*np.array([n[r % len(n)] for r in range(len(NN))])
    Cn[0] = n[0] - n[0]**2
    p = np.array(d["band"]["p"])
    # n(k) jump: derivative magnitude at Fermi points ~ Z; use n(k_F - 0.15) - n(k_F + 0.15)
    jumps = [float(nk(G, [k-0.15])[0] - nk(G, [k+0.15])[0]) for k in p]
    qs = np.linspace(0, np.pi, 181)
    r = np.arange(len(Cn))
    Sq = np.array([Cn[0] + 2*np.sum(Cn[1:]*np.cos(q*r[1:])) for q in qs])
    # tail of correlators
    tail = lambda a: float(np.abs(a[60:121]).max())
    pair = {k: [float(np.hypot(*v)) for v in vals] for k, vals in m["pair"].items()}
    run = d["runs"][-1]
    return dict(V=d["V"], var=d["var"], chi=run["chi"], S=run["S"], xi=[run["xi"][q][0] for q in "012"],
                n_sites=[round(x, 4) for x in n], cdw=float(np.ptp(n)/2),
                G_tail=tail(G), Cn_tail=tail(Cn), pair_r64=[pair[k][5] for k in "123"], pair_r16=[pair[k][1] for k in "123"],
                Sq_peaks=[(round(float(qs[i]), 3), round(float(Sq[i]), 3)) for i in np.argsort(-Sq)[:3]], nk_jumps=[round(j, 3) for j in jumps])


if __name__ == "__main__":
    for f in sys.argv[1:]:
        s = summary(f)
        print(f.split("/")[-1], json.dumps(s))
