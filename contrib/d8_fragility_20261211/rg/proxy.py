"""[heuristic RG] One-loop predictions for the one-orbital band proxies of effective_d8/dmrg.py:
eps(k) = W prod_a (cos k - cos k_a), max|eps| = 1, plus V1 n_x n_{x+1} (+ optional V2 n_x n_{x+2}).
Writes proxy.json."""
import json, sys
import numpy as np
from fragility import FermiSet, wrap

KF = {2: [0.809417375509, 2.33217528746],
      3: [0.388825241685, 1.570796327806, 2.752767414022],
      4: [1.12644505837, 2.015147595659],
      6: [0.587479955077, 1.257302378964, 1.88429027465, 2.554112698538],
      10: [0.505526693878, 0.970346510504, 1.373592896959, 1.767999756631, 2.171246143086, 2.636065959711]}


def proxy_set(ka):
    ka = np.asarray(ka)
    kk = np.linspace(-np.pi, np.pi, 200001)
    e = np.prod(np.cos(kk)[:, None] - np.cos(ka)[None, :], axis=1)
    W = 1 / np.abs(e).max()
    k = np.r_[ka, -ka]
    v = np.array([-W * np.sin(x) * np.prod([np.cos(x) - np.cos(y) for y in ka if y != abs(x)]) for x in k])
    filling = np.mean(W * e < 0)
    return FermiSet(k, v), filling


def interaction(V1, V2=0.0):
    t = [(V1, (0, 0), (1, 0), (1, 0), (0, 0))]
    if V2:
        t.append((V2, (0, 0), (2, 0), (2, 0), (0, 0)))
    return t


def strong_channels(fs, G, frac=0.3):
    D = np.abs(fs.dimless(G) * fs.mask_at(0))
    m = D.max()
    vecs, procs = [], []
    P = fs.P
    for a in range(P):
        for b in range(a + 1, P):
            for c in range(P):
                for d in range(c + 1, P):
                    if (a, b) > (c, d) or D[a, b, c, d] < frac * m:
                        continue
                    l = np.zeros(P); l[[c, d]] += 1; l[[a, b]] -= 1
                    if np.any(l):
                        vecs.append(l)
                        procs.append((fs.label(a) + fs.label(b) + "<-" + fs.label(c) + fs.label(d), float(D[a, b, c, d] / m)))
    rank = int(np.linalg.matrix_rank(np.array(vecs))) if vecs else 0
    procs.sort(key=lambda x: -x[1])
    return rank, procs[:8]


def analyse(F, V1, V2=0.0, lmax=400.0):
    fs, filling = proxy_set(KF[F])
    G = fs.gamma_from_twobody(interaction(V1, V2))
    G = np.where(fs.mis < 1e-9, G, 0.0)
    procs = fs.quartic_processes(G, tol=1e-9)
    procs = [p for p in procs if p['amp'] > 1e-12]
    L, dims = fs.cosine_dims(G, procs)
    r = fs.flow(G, lmax, threshold=1.0)
    rank, top = strong_channels(fs, r["G"]) if r["reason"] == "strong" else (0, [])
    vmin = fs.av.min()
    return dict(F=F, V1=V1, V2=V2, filling=float(filling), Lambda=fs.Lambda, v=fs.v.tolist(), k=fs.k.tolist(),
                n_resonant_nonforward=len(procs),
                resonant_types=sorted({p['chiral'].replace('0', '').replace('1', '').replace('2', '') for p in procs}),
                luttinger_positive=L['positive'],
                min_dim=float(min(d['dim'] for d in dims)) if dims and L['positive'] else None,
                lowest_dims=sorted([(round(d['dim'], 4), d['chiral']) for d in dims])[:6] if L['positive'] else None,
                l_strong=float(r["l_end"]) if r["reason"] == "strong" else None,
                gap_estimate_over_bandwidth=float(fs.Lambda * vmin * np.exp(-r["l_end"])) if r["reason"] == "strong" else None,
                xi_cells=float(np.exp(r["l_end"]) / fs.Lambda) if r["reason"] == "strong" else None,
                pinned_rank_heuristic=rank, strong_processes=top)


if __name__ == "__main__":
    res = []
    for F in (2, 3, 4, 6, 10):
        for V1 in (-0.5, -0.25, -0.1, 0.1, 0.25, 0.5, 1.0):
            a = analyse(F, V1)
            res.append(a)
            print(F, V1, "pos", a['luttinger_positive'], "mindim", a['min_dim'], "l*", a['l_strong'], "xi", a['xi_cells'],
                  "rank", a['pinned_rank_heuristic'], a['strong_processes'][:3], flush=True)
    json.dump(res, open("proxy.json", "w"), indent=1, default=float)
