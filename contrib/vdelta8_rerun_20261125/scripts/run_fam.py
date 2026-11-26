#!/usr/bin/env python3
"""V/Delta family driver (2026-11-25): codex/work_C190's Z2 DMRG (z2dmrg.py, models.py) on the two-valley family
    H = sum_j [ (XX - YY)/2 + D (XY - YX) + J_z ZZ ]_{j,j+1} + h_z sum_j Z_j,   J_z = r/4,  r = V/Delta, Delta = 1,
on its tuning condition 2D = t2 = Delta^2/2V, i.e. D = 1/(4 r).  Model name 'fam<r>' (fam8, fam40, ...), or
'fam<r>:<Dscale>' for D = Dscale/(4 r).  Field on every site (the STATUS convention).  Controls 'xx1', 'xx2' unchanged.
Only additions to run190.py: the model name, an optional per-stage Davidson cap (5th entry of a sched row, key 'maxit'
of 'final'), and the 'hz'/'mu' of the config are used as given.
usage: python run_fam.py <config.json> <outdir>"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import models as Mo
_orig = Mo.bond_family


def bond_family(name):
    if name.startswith('xyg'):          # calibration: anisotropic XY chain -[(1+g)/2 XX + (1-g)/2 YY] + h_z Z (U(1) broken by g)
        g = float(name[3:])
        return dict(Jx=-(1 + g) / 2, Jy=-(1 - g) / 2, Jz=0.0, D=0.0, hz0=None)
    if name.startswith('fam'):
        r, _, ds = name[3:].partition(':')
        r = float(r); ds = float(ds) if ds else 1.0
        return dict(Jx=0.5, Jy=-0.5, Jz=r / 4, D=ds / (4 * r), hz0=None)
    return _orig(name)


Mo.bond_family = bond_family
import run190
if __name__ == '__main__':
    run190.main()
