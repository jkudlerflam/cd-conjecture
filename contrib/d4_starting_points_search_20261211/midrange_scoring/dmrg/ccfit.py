"""Calabrese-Cardy fit of the open-chain entanglement profile at block bonds:
S(x) = (c/6) ln[(2L/pi) sin(pi x/L)] + b, x = block-bond positions excluding the outermost bond on each side."""
import json, glob, math, re
import numpy as np
def fit(S, L):
    nb = len(S) + 1; bs = L // nb
    xs = np.array([(i + 1) * bs for i in range(len(S))]); S = np.array(S)
    sel = slice(1, len(S) - 1) if len(S) > 4 else slice(0, len(S))
    X = np.log(2 * L / math.pi * np.sin(math.pi * xs[sel] / L))
    A = np.vstack([X / 6, np.ones_like(X)]).T
    c, b = np.linalg.lstsq(A, S[sel], rcond=None)[0]
    return c
out = []
files = sorted(glob.glob('data/q*_L*_J*.json'))
for f in files:
    if 'scan' in f: continue
    for r in json.load(open(f)):
        if len(r['S']) < 4: continue
        out.append((r['q'], r['J'], r['L'], ''.join(map(str, r['compo'])), r['hist'][-1]['maxchi'], fit(r['S'], r['L']), f))
for x in json.load(open('data/calib_single.json')):
    if len(x['S']) >= 4: out.append((x['q'], 'calib-' + x['kind'], x['L'], 'single', '-', fit(x['S'], x['L']), 'calib'))
for o in sorted(out, key=lambda o: (o[0], str(o[1]), o[3][:1], o[2])):
    print(f'q={o[0]} J={o[1]} L={o[2]} {o[3]} chi={o[4]} c_CC={o[5]:.2f}  ({o[6]})')
