"""Content of the eps^6 H_eff (q=1) from khier.py output: one-body energy/hops, pair contacts V(g),
two-body off-diagonal moves grouped by type, three-body diagonal additivity.  usage: python ana6.py L"""
import sys, json, numpy as np
L = int(sys.argv[1]); z = np.load(f'k8_L{L}_eps6.npz'); w = z['words']
occ = [tuple(j for j in range(L) if (int(s) >> j) & 1) for s in w]
N = np.array([len(o) for o in occ]); m = 4
def gaps(o): return tuple(sorted(((o[(i + 1) % len(o)] - o[i]) % L) for i in range(len(o))))
out = {}
for name in ('base', 'all'):
    H = z[f'{name}_6']; r = {}
    i1 = [i for i in range(len(w)) if N[i] == 1]
    E1 = H[i1[0], i1[0]]; r['E1'] = float(E1)
    hops = {}
    for i in i1:
        for j in i1:
            if i != j and abs(H[i, j]) > 1e-9:
                d = (occ[i][0] - occ[j][0]) % L; d = min(d, L - d); hops[d] = float(H[i, j])
    r['onebody_hops'] = hops
    i2 = [i for i in range(len(w)) if N[i] == 2]
    V = {}
    for i in i2:
        g = min(gaps(occ[i])); V.setdefault(g, set()).add(round(float(H[i, i] - 2 * E1), 9))
    r['V'] = {g: sorted(v) for g, v in sorted(V.items()) if g < L // 2 + 1}
    moves = {}
    for j in i2:
        for i in i2:
            if i == j or abs(H[i, j]) < 1e-9: continue
            a, b = occ[j], occ[i]
            ca = sorted(x % m for x in a); cb = sorted(x % m for x in b)
            moved = sorted(set(a) ^ set(b))
            if len(moved) == 2:
                typ = 'onebody_move_d%d' % min((moved[1] - moved[0]) % L, (moved[0] - moved[1]) % L)
            else:
                typ = 'twobody_' + ('Na_cons' if ca == cb else 'Na_change')
            key = f'{typ} gap{min(gaps(a))}->{min(gaps(b))}'
            moves.setdefault(key, set()).add(round(float(H[i, j]), 9))
    r['N2_moves'] = {k: sorted(v) for k, v in sorted(moves.items())}
    # 3-body additivity of diagonal: H_ii - 3E1 - sum_pairs V(consecutive gaps) using N=2 table
    Vd = {g: v[0] for g, v in r['V'].items() if len(v) == 1}
    res = []
    for i in range(len(w)):
        if N[i] != 3: continue
        o = occ[i]; gs = [(o[(k + 1) % 3] - o[k]) % L for k in range(3)]
        if max(gs) < 12: continue   # want the third particle far (> range) from the others' far side
        pred = 3 * E1 + sum(Vd.get(g, 0.) for g in gs if g <= 11)
        res.append(abs(H[i, i] - pred))
    r['N3_diag_additivity_resid'] = float(max(res, default=0))
    out[name] = r
    print(name, json.dumps(r, indent=1))
json.dump(out, open(f'ana6_L{L}.json', 'w'), indent=1)
