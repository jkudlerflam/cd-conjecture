#!/usr/bin/env python3
"""Infinite-chain rerun with the C177 code (vumps.py / vumps_fc.py unchanged) at an arbitrary D and h_z of the family
(2026-11-25).  usage: python vumps_tuned.py TAG r D hz out.json state.npz chi chi ...
Writes a temporary tune entry so that vumps_fc.main() runs unchanged, mode damped, 2-site cell, maxit 800."""
import sys, os, json
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
tag, r, D, hz, out, npz = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), sys.argv[5], sys.argv[6]
chis = sys.argv[7:]
import vumps_fc, builtins
_open = builtins.open


class _T:
    pass


def open_patched(fn, *a, **k):
    if str(fn).endswith('tune.json'):
        import io
        t2 = 1 / (2 * r)
        return io.StringIO(json.dumps([dict(r=r, t2=t2, dc0_dhz=-2.0, target_mu=-2.2,
                                             couplings=dict(Jx=.5, Jy=-.5, D=D, Jz=r / 4, hz=hz))]))
    return _open(fn, *a, **k)


vumps_fc.open = open_patched
sys.argv = ['vumps_fc.py', tag, '--r', str(r), '--n', '2', '--mode', 'damped', '--maxit', '800', '--chis'] + chis + ['--out', out, '--npz', npz]
vumps_fc.main()
