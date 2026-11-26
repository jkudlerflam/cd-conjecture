"""Soliton mass of the analogue from the splitting of its two lowest parity states, dE(L) ~ e^{-M L}.
Prints the local masses -d ln dE / dL and the mass law M = M(0.2) (g/0.2)^{1/(2 - 1/K)} used everywhere else."""
import os, json, glob, math
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'xyz_out')
K = 0.780; B = 1 / (2 - 1 / K)
for g in ('0.2', '0.1', '0.05'):
    rows = []
    for f in sorted(glob.glob(os.path.join(OUT, f'xg*_{g}_P0.json')), key=lambda s: int(os.path.basename(s).split('_')[0][2:])):
        a = json.load(open(f)); b = json.load(open(f.replace('_P0', '_P1')))
        rows.append((a['L'], b['E'] - a['E'], max(a['trunc'][-1], b['trunc'][-1])))
    print(f'g = {g}: ' + '  '.join(f'L={L}: dE={d:.3e}' for L, d, _ in rows) + f'   (max discarded weight {max(t for *_, t in rows):.0e})')
    loc = [(L1, L2, -math.log(d2 / d1) / (L2 - L1)) for (L1, d1, _), (L2, d2, _) in zip(rows, rows[1:])]
    print('    local M: ' + '  '.join(f'{L1}-{L2}: {m:.4f}' for L1, L2, m in loc))
M02 = 0.0798
print(f'\nmass law M = {M02} (g/0.2)^{B:.4f}: predicts M(0.1) = {M02 * 0.5 ** B:.4f}, M(0.05) = {M02 * 0.25 ** B:.4f}')
print('locking lengths 1/M of the calibration couplings: ' + ', '.join(f'g={g}: {1 / (M02 * (g / 0.2) ** B):.0f}' for g in (0.032, 0.0219, 0.0195, 0.0118, 0.0072, 0.0044)))
