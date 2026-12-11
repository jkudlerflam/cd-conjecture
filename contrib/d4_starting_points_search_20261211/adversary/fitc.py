"""Central-charge fits from open-chain DMRG entanglement profiles (data/dmrg_open.jsonl).
fit_profile: S(l) = (c/6) ln[(2L/pi) sin(pi l/L)] + a_{l mod 4}, l in [lmin, L-lmin] (one constant per residue class mod 4).
size-diff:   c = 6 [S_L2(L2/2) - S_L1(L1/2)] / ln(L2/L1) (same residue of L/2 mod 4 required)."""
import json, sys, collections
import numpy as np

def load(fn='data/dmrg_open.jsonl'):
    best = {}
    for line in open(fn):
        r = json.loads(line)
        k = (r['name'], r['L'])
        if k not in best or r['chi'] >= best[k]['chi']:
            best[k] = r
    return best

def fit_profile(S, L, lmin=None):
    S = np.asarray(S); l = np.arange(1, L)
    if lmin is None: lmin = max(2, L // 8)
    m = (l >= lmin) & (l <= L - lmin)
    x = np.log(2 * L / np.pi * np.sin(np.pi * l[m] / L)) / 6
    cols = [x] + [((l[m] % 4) == r).astype(float) for r in range(4)]
    A = np.stack(cols, 1)
    keep = A[:, 1:].sum(0) > 0
    A = np.concatenate([A[:, :1], A[:, 1:][:, keep]], 1)
    coef, *_ = np.linalg.lstsq(A, S[m], rcond=None)
    return coef[0]

if __name__ == '__main__':
    best = load(sys.argv[1] if len(sys.argv) > 1 else 'data/dmrg_open.jsonl')
    by = collections.defaultdict(dict)
    for (n, L), r in best.items(): by[n][L] = r
    for n in sorted(by):
        Ls = sorted(by[n])
        print(f'== {n}')
        for L in Ls:
            r = by[n][L]
            print(f'  L={L:3d} chi={r["chi"]:5d} trunc={r["trunc"]:.1e} E={r["E"]:.8f} Smid={r["S"][L//2-1]:.4f} c_prof={fit_profile(r["S"], L):.3f} c_prof(lmin=L/4)={fit_profile(r["S"], L, L//4):.3f}')
        for i in range(len(Ls)):
            for j in range(i + 1, len(Ls)):
                L1, L2 = Ls[i], Ls[j]
                if (L1 // 2) % 4 == (L2 // 2) % 4:
                    c = 6 * (by[n][L2]['S'][L2 // 2 - 1] - by[n][L1]['S'][L1 // 2 - 1]) / np.log(L2 / L1)
                    print(f'  c_mid({L1},{L2}) = {c:.3f}')
