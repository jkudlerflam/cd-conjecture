"""R4(r) = |pi harmonic of <S+_i S+_j>| / |pi harmonic of <S-_i S+_j>| in the analogue, with the V/Delta = 8 session's
centred-pair estimator (ana_anom.py: rows i = L/2 - s - a, a = 0..3, windows |j - i - 2s| <= w, trapezoid edges).
<S+> = 0 by parity, so there is nothing to subtract.  First order in g: R4 = C (r/xi)^(2 - x4).
Detuned files (q != 0, a spiral anisotropy): A2 is demodulated at pi + q/2 in i + j, the gauge image of the qubit chain's pi."""
import json, sys, os, glob, math, numpy as np
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'xyz_out')
M02, B = 0.0798, 1 / (2 - 1 / 0.780)
def xi(g): return float('inf') if g == 0 else 1 / (M02 * (g / 0.2) ** B)
def ratio(d, s, sgn=1):
    q = d.get('q', 0.0); L = d['L']; w = 4 if s <= 4 else 6 if s == 8 else 8; va = []; vn = []
    for a in range(4):
        i = L // 2 - s - a
        if str(i) not in d['anom']: continue
        pp = [complex(x, y) for x, y in d['anom'][str(i)]['pp']]; mp = [complex(x, y) for x, y in d['anom'][str(i)]['mp']]
        js = [j for j in range(i + 1, L) if abs((j - i) - 2 * s) <= w]
        if len(js) < 2 * w + 1: continue
        wt = np.array([0.5 if abs((j - i) - 2 * s) == w else 1.0 for j in js])
        vn.append(np.sum(wt * np.array([mp[j - i - 1] for j in js]) * (-1.0) ** (np.array(js) - i)) / wt.sum())
        va.append(np.sum(wt * np.array([pp[j - i - 1] for j in js]) * (-1.0) ** (np.array(js) + i) * np.exp(-1j * sgn * q * (np.array(js) + i) / 2)) / wt.sum())
    if not vn: return None
    return abs(np.mean(va)) / abs(np.mean(vn))
pat = os.path.join(OUT, sys.argv[1] if len(sys.argv) > 1 else 'xa*.json')
rows = []
for f in sorted(glob.glob(pat), key=lambda s: (json.load(open(s))['L'], json.load(open(s))['g'])):
    d = json.load(open(f)); R = {2 * s: max(ratio(d, s, 1), ratio(d, s, -1)) for s in (4, 8, 16, 32, 64) if ratio(d, s) is not None}
    rows.append((d['L'], d['g'], R))
    sl = math.log(R[32] / R[8]) / math.log(4) if R.get(8) and R.get(32) and R[8] > 0 else float('nan')
    print(f"L={d['L']} g={d['g']:<7} q={d.get('q', 0.0):<7} xi={xi(d['g']):7.0f}  " + '  '.join(f'r={r}: R4={v:.4f}' for r, v in R.items()) + f'   slope(8-32) {sl:.2f}')
