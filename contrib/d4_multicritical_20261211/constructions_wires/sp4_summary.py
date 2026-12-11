"""Summarise data/sp4_*.json: Casimir c (8,12) and (4,12), v, and scaling dimensions x = dE L/(2 pi v) at L = 12
for the lowest levels at momentum 0, pi/2 (n=3), pi (relative to the ground-state momentum)."""
import json, glob, numpy as np
rows = []
for f in glob.glob('data/sp4_*.json'):
    try:
        r = json.load(open(f))
    except Exception:
        continue
    L12 = r['L'].get('12')
    if L12 is None:
        continue
    v = L12['v']; k0 = L12['k0']; lev = L12['levels']
    def x(n):
        n = (k0 + n) % 12
        key = str(n) if str(n) in lev else str((12 - n) % 12)
        return [round(e * 12 / (2 * np.pi * v), 3) for e in lev[key]] if key in lev else None
    rows.append((r['phi_over_pi'], r.get('c_8_12'), r.get('c_4_12'), v, k0, x(0), x(3), x(6)))
print('phi/pi  c(8,12)  c(4,12)  v(12)  k0  x[dk=0]  x[dk=pi/2]  x[dk=pi]')
for row in sorted(rows):
    print('%.4f  %.3f  %.3f  %.3f  %d  %s  %s  %s' % row)
