"""Qubit-chain R4 (V/Delta = 40, L = 128; measured by the V/Delta = 8 rerun session, contrib/vdelta8_rerun_20261125,
tables/anomalous_vdelta40.txt, final states: sym40 even chi = 512, the others chi = 384) mapped onto the analogue (anom_ratio.py, xyz_out/xa*, xad*): effective coupling g and
quartet locking length xi = 1/M, M = 0.0798 (g/0.2)^{1/(2 - x4)}, separation by separation.
Resonant calibration for sym40_n316; detuned calibration at q = 0.022 for p153_n316 (measured q4 = 2(Q - pi) = 0.024 to 0.025).
Locking at phase 1.53 needs xi < 273, that is R4(r = 16) > about 0.30 at this size."""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
M02, B = 0.0798, 1 / (2 - 1 / 0.780)
def xi(g): return 1 / (M02 * (g / 0.2) ** B)
sys.argv = ['x', 'none']; src = open(os.path.join(HERE, 'anom_ratio.py')).read().split('pat = ')[0]; exec(src)
def cal(name):
    d = json.load(open(os.path.join(HERE, 'xyz_out', name)))
    return {2 * s: max(ratio(d, s, 1), ratio(d, s, -1)) / d['g'] for s in (4, 8, 16, 32)}
RES = cal('xa128_0.0024.json'); DET = cal('xad128_0.0044_q0.022.json')
R = [8, 16, 32, 64]
data = {   # final states: connected | raw (tables/anomalous_vdelta40.txt, rows *_final and *_chi384s3)
    'sym40_n316 P0 d=2 (chi 512)': ((0.017, 0.024, 0.038, 0.054), (0.010, 0.011, 0.026, 0.023), RES),
    'sym40_n316 P1 d=2 (chi 384)': ((0.012, 0.017, 0.027, 0.038), (0.010, 0.013, 0.024, 0.027), RES),
    'sym40_n316 P0 d=3 (chi 512)': ((0.021, 0.032, 0.046, 0.061), (0.016, 0.022, 0.033, 0.036), RES),
    'sym40_n316 P1 d=3 (chi 384)': ((0.017, 0.026, 0.035, 0.046), (0.015, 0.022, 0.032, 0.038), RES),
    'p153_n316 P0 d=2 (chi 384)': ((0.014, 0.020, 0.031, 0.042), (0.010, 0.010, 0.023, 0.020), DET),
    'p153_n316 P1 d=2 (chi 384)': ((0.010, 0.014, 0.022, 0.028), (0.009, 0.011, 0.020, 0.022), DET),
    'p153_n316 P0 d=3 (chi 384)': ((0.019, 0.028, 0.038, 0.048), (0.015, 0.021, 0.030, 0.030), DET),
    'p153_n316 P1 d=3 (chi 384)': ((0.015, 0.022, 0.029, 0.033), (0.015, 0.021, 0.028, 0.029), DET),
}
print('analogue R4/g at L = 128, r = 8, 16, 32, 64: resonant ' + ', '.join(f'{RES[r]:.2f}' for r in R) + '; detuned (q = 0.022) ' + ', '.join(f'{DET[r]:.2f}' for r in R))
print(f'locking at phase 1.53 (xi = 273, g = 0.0219) would read R4(r = 16) = {0.0219 * DET[16]:.3f}\n')
out = {}
for k, (conn, raw, c) in data.items():
    for lab, v in (('connected', conn), ('raw', raw)):
        g = [x / c[r] for x, r in zip(v, R)]
        print(f'{k:32s} {lab:9s} g = ' + ', '.join(f'{x:.5f}' for x in g) + '   xi = ' + ', '.join(f'{xi(x):6.0f}' for x in g))
        out.setdefault((k.split()[0], lab), []).extend(xi(x) for x in g)
print()
for (bond, lab), v in out.items(): print(f'{bond:12s} {lab:9s}: xi = {min(v):.0f} to {max(v):.0f}')
rs = [(k, v[0]) for k, v in data.items()]
for P in ('P0', 'P1'):
    for d in ('d=2', 'd=3'):
        a = [x for k, x in rs if k.startswith('p153') and P in k and d in k][0]; b = [x for k, x in rs if k.startswith('sym40') and P in k and d in k][0]
        print(f'R4(p153)/R4(sym40), {P} {d}, connected: ' + ', '.join(f'{x / y:.2f}' for x, y in zip(a, b)))
