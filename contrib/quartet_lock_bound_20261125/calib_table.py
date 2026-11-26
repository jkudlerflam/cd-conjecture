"""Resonant analogue: discarded weights, the pair exponent (C193b estimator, both frozen ranges) and c_two at every size pair, against the locking length.
Shows that locking lowers the pair exponent and raises c_two (free ends: the locked finite chain is a two-vacuum cat)."""
import json, sys, os, numpy as np, math
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'xyz_out')
sys.path.insert(0, os.path.join(HERE, '..', '..', 'codex', 'work_C193', 'ckpt_meas'))
import ana193 as A
sys.path.insert(0, os.path.join(HERE, 'lib'))
import z2dmrg as Z
FZ = [[0.10, 0.30], [0.15, 0.38]]
M02, B = 0.0798, 1/(2-1/0.780)
gs = ['0', '0.032', '0.0219', '0.0195', '0.0118', '0.0072', '0.0044']
Ls = [64, 128, 256, 512]
def xi(g): return float('inf') if float(g) == 0 else 1/(M02*(float(g)/0.2)**B)
D = {(L, g): json.load(open(os.path.join(OUT, f'xc{L}_{g}.json'))) for L in Ls for g in gs if os.path.exists(os.path.join(OUT, f'xc{L}_{g}.json'))}
print('truncation (last sweep), Sbar6 history tail')
for k, d in D.items():
    h = [x for x in d['Sbar6_hist'] if x is not None]
    print(k, '%.1e' % d['trunc'][-1], ' dS6(last two)=%.1e' % (h[-1]-h[-2] if len(h) > 1 else float('nan')))
print()
print('pair exponent (EP, the two frozen ranges) and its momentum Q')
for g in gs:
    s = f'g={g:7s} xi={xi(g):7.0f} '
    for L in Ls:
        if (L, g) not in D: continue
        d = D[(L, g)]
        Dd = {(0, int(i0)): np.array([a + 1j*b for a, b in v]) for i0, v in d['Dt'].items()}
        p = A.EP(dict(L=L, D=Dd), 0, FZ)
        s += f'| L={L}: Q={p["Q"]:+.4f} eta=' + '/'.join(f'{e:.4f}' for e in p['eta']) + ' '
    print(s)
print()
print('c_two(L->2L) = (6/ln2)(Sbar_W(2L)-Sbar_W(L))')
for W in (1, 6, 12):
    for g in gs:
        s = f'W={W:2d} g={g:7s} xi={xi(g):7.0f} '
        for L in Ls[:-1]:
            if (2 * L, g) not in D: continue
            c = 6/math.log(2)*(Z.sbar(D[(2*L, g)]['S'], 2*L, W) - Z.sbar(D[(L, g)]['S'], L, W))
            c0 = 6/math.log(2)*(Z.sbar(D[(2*L, '0')]['S'], 2*L, W) - Z.sbar(D[(L, '0')]['S'], L, W))
            s += f'| {L}->{2*L}: {c:.4f} (d={c-c0:+.4f}) '
        print(s)
