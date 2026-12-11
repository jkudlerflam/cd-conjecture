"""Tables for README: ring N = 6, Lsq = 10 (squeezed density 0.6) SU(2) rods; label gap, J_equiv (t-J at L = 10
with the same triplet gap, J(P-1) convention), chord c, PR8 thresholds.  usage: python summarize.py"""
import json, numpy as np
from transmit import T2
tj = {}
for l in open('data/calib_tJ_n2_L10.log'):
    r = json.loads(l); tj[r['J']] = r['E'][1] - r['E'][0]
Js = np.array(sorted(tj)); G = np.array([tj[j] for j in Js])
def Jeq(g): return float(np.exp(np.interp(np.log(g), np.log(G), np.log(Js)))) if g <= G.max() else float('nan')
rows = {}
for l in open('data/gapscan.jsonl'):
    r = json.loads(l)
    if r['n'] == 2 and r['N'] == 6 and r['Lsq'] == 10 and r.get('pbc', True): rows[(r['s'], r['U'])] = r
pr8 = {}
for l in open('data/pr8.jsonl'):
    r = json.loads(l)
    if r['n'] == 2 and r['N'] == 6: pr8[(r['s'], r['U'])] = r['dEc1']
kF = np.pi * 0.6 / 2          # per-species k_F at squeezed density 0.6 (rough relative momentum scale)
rho_os = 0.6 * (1 - np.sin(2 * np.pi * 0.6) / (2 * np.pi * 0.6))
print('| s | U/t | delta | over barrier at k_F? | T^2(k_F) | gap | L*gap | J_equiv | J_equiv/(t delta/2) | chord c | dEc1 (ED, L) | Dc(n=2) est |')
print('|---|---|---|---|---|---|---|---|---|---|---|---|')
for (s, U) in sorted(rows):
    r = rows[(s, U)]; g = r['gap_label']; je = Jeq(g)
    over = U < 4 * (1 - np.cos(kF))
    print(f"| {s} | {U:g} | {r['delta']:.3g} | {'yes' if over else 'no'} | {T2(U, s, kF):.2g} | {g:.4g} | {r['Lgap']:.3g} | {je:.3g} | "
          f"{je / (r['delta'] / 2):.2f} | {r['chord_c']:.2f} | {pr8.get((s, U), float('nan')):.3g} | {4 * rho_os * je:.3g} |")
print('t-J L=10 (3,3) reference: J, gap, chord c')
for l in open('data/calib_tJ_n2_L10.log'):
    r = json.loads(l); print(r['J'], round(r['E'][1] - r['E'][0], 5), round(r['c_chord'], 3))
